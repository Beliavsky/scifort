! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_censored_nd_bridge
    !! SciFort extension: independent censoring-group axis reductions over native kernels.
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use, intrinsic :: iso_fortran_env, only : int64
    use scifort_censored_bridge, only : censored_normal_loglikelihood
    use scifort_censored_bridge, only : censored_normal_nnlf
    use scifort_censored_bridge, only : censored_exponential_loglikelihood
    use scifort_censored_bridge, only : censored_exponential_nnlf
    use scifort_censored_bridge, only : censored_weibull_loglikelihood
    use scifort_censored_bridge, only : censored_weibull_nnlf
    use scifort_censored_bridge, only : censored_lognormal_loglikelihood
    use scifort_censored_bridge, only : censored_lognormal_nnlf
    use scifort_censored_bridge, only : censored_gamma_loglikelihood
    use scifort_censored_bridge, only : censored_gamma_nnlf
    use scifort_censored_bridge, only : censored_beta_loglikelihood
    use scifort_censored_bridge, only : censored_beta_nnlf
    use scifort_censored_bridge, only : censored_logistic_loglikelihood
    use scifort_censored_bridge, only : censored_logistic_nnlf
    use scifort_censored_bridge, only : censored_laplace_loglikelihood
    use scifort_censored_bridge, only : censored_laplace_nnlf
    use scifort_censored_bridge, only : censored_cauchy_loglikelihood
    use scifort_censored_bridge, only : censored_cauchy_nnlf
    use scifort_censored_bridge, only : censored_rayleigh_loglikelihood
    use scifort_censored_bridge, only : censored_rayleigh_nnlf
    use scifort_censored_bridge, only : censored_halfnorm_loglikelihood
    use scifort_censored_bridge, only : censored_halfnorm_nnlf
    use scifort_censored_bridge, only : censored_halfcauchy_loglikelihood
    use scifort_censored_bridge, only : censored_halfcauchy_nnlf
    use scifort_censored_bridge, only : censored_halflogistic_loglikelihood
    use scifort_censored_bridge, only : censored_halflogistic_nnlf
    use scifort_censored_bridge, only : censored_gumbel_r_loglikelihood
    use scifort_censored_bridge, only : censored_gumbel_r_nnlf
    use scifort_censored_bridge, only : censored_gumbel_l_loglikelihood
    use scifort_censored_bridge, only : censored_gumbel_l_nnlf
    use scifort_censored_bridge, only : censored_levy_loglikelihood
    use scifort_censored_bridge, only : censored_levy_nnlf
    use scifort_censored_bridge, only : censored_levy_l_loglikelihood
    use scifort_censored_bridge, only : censored_levy_l_nnlf
    use scifort_censored_bridge, only : censored_landau_loglikelihood
    use scifort_censored_bridge, only : censored_landau_nnlf
    use scifort_censored_bridge, only : censored_uniform_loglikelihood
    use scifort_censored_bridge, only : censored_uniform_nnlf
    use scifort_censored_bridge, only : censored_arcsine_loglikelihood
    use scifort_censored_bridge, only : censored_arcsine_nnlf
    use scifort_censored_bridge, only : censored_cosine_loglikelihood
    use scifort_censored_bridge, only : censored_cosine_nnlf
    use scifort_censored_bridge, only : censored_anglit_loglikelihood
    use scifort_censored_bridge, only : censored_anglit_nnlf
    use scifort_censored_bridge, only : censored_semicircular_loglikelihood
    use scifort_censored_bridge, only : censored_semicircular_nnlf
    use scifort_censored_bridge, only : censored_maxwell_loglikelihood
    use scifort_censored_bridge, only : censored_maxwell_nnlf
    use scifort_censored_bridge, only : censored_moyal_loglikelihood
    use scifort_censored_bridge, only : censored_moyal_nnlf
    use scifort_censored_bridge, only : censored_hypsecant_loglikelihood
    use scifort_censored_bridge, only : censored_hypsecant_nnlf
    use scifort_censored_bridge, only : censored_gibrat_loglikelihood
    use scifort_censored_bridge, only : censored_gibrat_nnlf
    use scifort_censored_bridge, only : censored_wald_loglikelihood
    use scifort_censored_bridge, only : censored_wald_nnlf
    use scifort_censored_bridge, only : censored_kstwobign_loglikelihood
    use scifort_censored_bridge, only : censored_kstwobign_nnlf
    use scifort_censored_bridge, only : censored_erlang_loglikelihood
    use scifort_censored_bridge, only : censored_erlang_nnlf
    use scifort_censored_bridge, only : censored_invgamma_loglikelihood
    use scifort_censored_bridge, only : censored_invgamma_nnlf
    use scifort_censored_bridge, only : censored_invgauss_loglikelihood
    use scifort_censored_bridge, only : censored_invgauss_nnlf
    use scifort_censored_bridge, only : censored_recipinvgauss_loglikelihood
    use scifort_censored_bridge, only : censored_recipinvgauss_nnlf
    use scifort_censored_bridge, only : censored_dgamma_loglikelihood
    use scifort_censored_bridge, only : censored_dgamma_nnlf
    use scifort_censored_bridge, only : censored_dweibull_loglikelihood
    use scifort_censored_bridge, only : censored_dweibull_nnlf
    use scifort_censored_bridge, only : censored_loggamma_loglikelihood
    use scifort_censored_bridge, only : censored_loggamma_nnlf
    use scifort_censored_bridge, only : censored_gennorm_loglikelihood
    use scifort_censored_bridge, only : censored_gennorm_nnlf
    use scifort_censored_bridge, only : censored_halfgennorm_loglikelihood
    use scifort_censored_bridge, only : censored_halfgennorm_nnlf
    use scifort_censored_bridge, only : censored_laplace_asymmetric_loglikelihood
    use scifort_censored_bridge, only : censored_laplace_asymmetric_nnlf
    use scifort_censored_bridge, only : censored_genlogistic_loglikelihood
    use scifort_censored_bridge, only : censored_genlogistic_nnlf
    use scifort_censored_bridge, only : censored_gompertz_loglikelihood
    use scifort_censored_bridge, only : censored_gompertz_nnlf
    use scifort_censored_bridge, only : censored_invweibull_loglikelihood
    use scifort_censored_bridge, only : censored_invweibull_nnlf
    use scifort_censored_bridge, only : censored_weibull_max_loglikelihood
    use scifort_censored_bridge, only : censored_weibull_max_nnlf
    use scifort_censored_bridge, only : censored_fatiguelife_loglikelihood
    use scifort_censored_bridge, only : censored_fatiguelife_nnlf
    use scifort_censored_bridge, only : censored_powerlaw_loglikelihood
    use scifort_censored_bridge, only : censored_powerlaw_nnlf
    use scifort_censored_bridge, only : censored_fisk_loglikelihood
    use scifort_censored_bridge, only : censored_fisk_nnlf
    use scifort_censored_bridge, only : censored_lomax_loglikelihood
    use scifort_censored_bridge, only : censored_lomax_nnlf
    use scifort_censored_bridge, only : censored_pareto_loglikelihood
    use scifort_censored_bridge, only : censored_pareto_nnlf
    use scifort_censored_bridge, only : censored_loglaplace_loglikelihood
    use scifort_censored_bridge, only : censored_loglaplace_nnlf
    use scifort_censored_bridge, only : censored_kappa3_loglikelihood
    use scifort_censored_bridge, only : censored_kappa3_nnlf
    use scifort_censored_bridge, only : censored_exponpow_loglikelihood
    use scifort_censored_bridge, only : censored_exponpow_nnlf
    use scifort_censored_bridge, only : censored_powernorm_loglikelihood
    use scifort_censored_bridge, only : censored_powernorm_nnlf
    use scifort_censored_bridge, only : censored_genhalflogistic_loglikelihood
    use scifort_censored_bridge, only : censored_genhalflogistic_nnlf
    use scifort_censored_bridge, only : censored_truncexpon_loglikelihood
    use scifort_censored_bridge, only : censored_truncexpon_nnlf
    use scifort_censored_bridge, only : censored_bradford_loglikelihood
    use scifort_censored_bridge, only : censored_bradford_nnlf
    use scifort_censored_bridge, only : censored_t_loglikelihood
    use scifort_censored_bridge, only : censored_t_nnlf
    use scifort_censored_bridge, only : censored_chi2_loglikelihood
    use scifort_censored_bridge, only : censored_chi2_nnlf
    use scifort_censored_bridge, only : censored_chi_loglikelihood
    use scifort_censored_bridge, only : censored_chi_nnlf
    use scifort_censored_bridge, only : censored_nakagami_loglikelihood
    use scifort_censored_bridge, only : censored_nakagami_nnlf
    use scifort_censored_bridge, only : censored_rdist_loglikelihood
    use scifort_censored_bridge, only : censored_rdist_nnlf
    use scifort_censored_bridge, only : censored_skewnorm_loglikelihood
    use scifort_censored_bridge, only : censored_skewnorm_nnlf
    use scifort_censored_bridge, only : censored_pearson3_loglikelihood
    use scifort_censored_bridge, only : censored_pearson3_nnlf
    use scifort_censored_bridge, only : censored_genextreme_loglikelihood
    use scifort_censored_bridge, only : censored_genextreme_nnlf
    use scifort_censored_bridge, only : censored_genpareto_loglikelihood
    use scifort_censored_bridge, only : censored_genpareto_nnlf
    use scifort_censored_bridge, only : censored_skewcauchy_loglikelihood
    use scifort_censored_bridge, only : censored_skewcauchy_nnlf
    use scifort_censored_bridge, only : censored_foldnorm_loglikelihood
    use scifort_censored_bridge, only : censored_foldnorm_nnlf
    use scifort_censored_bridge, only : censored_foldcauchy_loglikelihood
    use scifort_censored_bridge, only : censored_foldcauchy_nnlf
    use scifort_censored_bridge, only : censored_tukeylambda_loglikelihood
    use scifort_censored_bridge, only : censored_tukeylambda_nnlf
    use scifort_censored_bridge, only : censored_kstwo_loglikelihood
    use scifort_censored_bridge, only : censored_kstwo_nnlf
    use scifort_censored_bridge, only : censored_ksone_loglikelihood
    use scifort_censored_bridge, only : censored_ksone_nnlf
    use scifort_censored_bridge, only : censored_irwinhall_loglikelihood
    use scifort_censored_bridge, only : censored_irwinhall_nnlf
    use scifort_censored_bridge, only : censored_triang_loglikelihood
    use scifort_censored_bridge, only : censored_triang_nnlf
    use scifort_censored_bridge, only : censored_vonmises_loglikelihood
    use scifort_censored_bridge, only : censored_vonmises_nnlf
    use scifort_censored_bridge, only : censored_vonmises_line_loglikelihood
    use scifort_censored_bridge, only : censored_vonmises_line_nnlf
    use scifort_censored_bridge, only : censored_wrapcauchy_loglikelihood
    use scifort_censored_bridge, only : censored_wrapcauchy_nnlf
    use scifort_censored_bridge, only : censored_rice_loglikelihood
    use scifort_censored_bridge, only : censored_rice_nnlf
    use scifort_censored_bridge, only : censored_exponnorm_loglikelihood
    use scifort_censored_bridge, only : censored_exponnorm_nnlf
    use scifort_censored_bridge, only : censored_rel_breitwigner_loglikelihood
    use scifort_censored_bridge, only : censored_rel_breitwigner_nnlf
    use scifort_censored_bridge, only : censored_argus_loglikelihood
    use scifort_censored_bridge, only : censored_argus_nnlf
    use scifort_censored_bridge, only : censored_alpha_loglikelihood
    use scifort_censored_bridge, only : censored_alpha_nnlf
    use scifort_censored_bridge, only : censored_levy_stable_loglikelihood
    use scifort_censored_bridge, only : censored_levy_stable_nnlf
    use scifort_censored_bridge, only : censored_studentized_range_loglikelihood
    use scifort_censored_bridge, only : censored_studentized_range_nnlf
    use scifort_censored_bridge, only : censored_nct_loglikelihood
    use scifort_censored_bridge, only : censored_nct_nnlf
    use scifort_censored_bridge, only : censored_geninvgauss_loglikelihood
    use scifort_censored_bridge, only : censored_geninvgauss_nnlf
    use scifort_censored_bridge, only : censored_norminvgauss_loglikelihood
    use scifort_censored_bridge, only : censored_norminvgauss_nnlf
    use scifort_censored_bridge, only : censored_genhyperbolic_loglikelihood
    use scifort_censored_bridge, only : censored_genhyperbolic_nnlf
    use scifort_censored_bridge, only : censored_ncx2_loglikelihood
    use scifort_censored_bridge, only : censored_ncx2_nnlf
    use scifort_censored_bridge, only : censored_ncf_loglikelihood
    use scifort_censored_bridge, only : censored_ncf_nnlf
    use scifort_censored_bridge, only : censored_dpareto_lognorm_loglikelihood
    use scifort_censored_bridge, only : censored_dpareto_lognorm_nnlf
    use scifort_censored_bridge, only : censored_gausshyper_loglikelihood
    use scifort_censored_bridge, only : censored_gausshyper_nnlf
    use scifort_censored_bridge, only : censored_kappa4_loglikelihood
    use scifort_censored_bridge, only : censored_kappa4_nnlf
    use scifort_censored_bridge, only : censored_crystalball_loglikelihood
    use scifort_censored_bridge, only : censored_crystalball_nnlf
    use scifort_censored_bridge, only : censored_gengamma_loglikelihood
    use scifort_censored_bridge, only : censored_gengamma_nnlf
    use scifort_censored_bridge, only : censored_truncnorm_loglikelihood
    use scifort_censored_bridge, only : censored_truncnorm_nnlf
    use scifort_censored_bridge, only : censored_truncweibull_min_loglikelihood
    use scifort_censored_bridge, only : censored_truncweibull_min_nnlf
    use scifort_censored_bridge, only : censored_f_loglikelihood
    use scifort_censored_bridge, only : censored_f_nnlf
    use scifort_censored_bridge, only : censored_jf_skew_t_loglikelihood
    use scifort_censored_bridge, only : censored_jf_skew_t_nnlf
    use scifort_censored_bridge, only : censored_loguniform_loglikelihood
    use scifort_censored_bridge, only : censored_loguniform_nnlf
    use scifort_censored_bridge, only : censored_truncpareto_loglikelihood
    use scifort_censored_bridge, only : censored_truncpareto_nnlf
    use scifort_censored_bridge, only : censored_johnsonsb_loglikelihood
    use scifort_censored_bridge, only : censored_johnsonsb_nnlf
    use scifort_censored_bridge, only : censored_johnsonsu_loglikelihood
    use scifort_censored_bridge, only : censored_johnsonsu_nnlf
    use scifort_censored_bridge, only : censored_genexpon_loglikelihood
    use scifort_censored_bridge, only : censored_genexpon_nnlf
    use scifort_censored_bridge, only : censored_exponweib_loglikelihood
    use scifort_censored_bridge, only : censored_exponweib_nnlf
    use scifort_censored_bridge, only : censored_mielke_loglikelihood
    use scifort_censored_bridge, only : censored_mielke_nnlf
    use scifort_censored_bridge, only : censored_powerlognorm_loglikelihood
    use scifort_censored_bridge, only : censored_powerlognorm_nnlf
    use scifort_censored_bridge, only : censored_betaprime_loglikelihood
    use scifort_censored_bridge, only : censored_betaprime_nnlf
    use scifort_censored_bridge, only : censored_trapezoid_loglikelihood
    use scifort_censored_bridge, only : censored_trapezoid_nnlf
    use scifort_censored_bridge, only : censored_burr_loglikelihood
    use scifort_censored_bridge, only : censored_burr_nnlf
    use scifort_censored_bridge, only : censored_burr12_loglikelihood
    use scifort_censored_bridge, only : censored_burr12_nnlf
    implicit none
    private
    public :: censored_nd_normal_loglikelihood
    public :: censored_nd_normal_nnlf
    public :: censored_nd_exponential_loglikelihood
    public :: censored_nd_exponential_nnlf
    public :: censored_nd_weibull_loglikelihood
    public :: censored_nd_weibull_nnlf
    public :: censored_nd_lognormal_loglikelihood
    public :: censored_nd_lognormal_nnlf
    public :: censored_nd_gamma_loglikelihood
    public :: censored_nd_gamma_nnlf
    public :: censored_nd_beta_loglikelihood
    public :: censored_nd_beta_nnlf
    public :: censored_nd_logistic_loglikelihood
    public :: censored_nd_logistic_nnlf
    public :: censored_nd_laplace_loglikelihood
    public :: censored_nd_laplace_nnlf
    public :: censored_nd_cauchy_loglikelihood
    public :: censored_nd_cauchy_nnlf
    public :: censored_nd_rayleigh_loglikelihood
    public :: censored_nd_rayleigh_nnlf
    public :: censored_nd_halfnorm_loglikelihood
    public :: censored_nd_halfnorm_nnlf
    public :: censored_nd_halfcauchy_loglikelihood
    public :: censored_nd_halfcauchy_nnlf
    public :: censored_nd_halflogistic_loglikelihood
    public :: censored_nd_halflogistic_nnlf
    public :: censored_nd_gumbel_r_loglikelihood
    public :: censored_nd_gumbel_r_nnlf
    public :: censored_nd_gumbel_l_loglikelihood
    public :: censored_nd_gumbel_l_nnlf
    public :: censored_nd_levy_loglikelihood
    public :: censored_nd_levy_nnlf
    public :: censored_nd_levy_l_loglikelihood
    public :: censored_nd_levy_l_nnlf
    public :: censored_nd_landau_loglikelihood
    public :: censored_nd_landau_nnlf
    public :: censored_nd_uniform_loglikelihood
    public :: censored_nd_uniform_nnlf
    public :: censored_nd_arcsine_loglikelihood
    public :: censored_nd_arcsine_nnlf
    public :: censored_nd_cosine_loglikelihood
    public :: censored_nd_cosine_nnlf
    public :: censored_nd_anglit_loglikelihood
    public :: censored_nd_anglit_nnlf
    public :: censored_nd_semicircular_loglikelihood
    public :: censored_nd_semicircular_nnlf
    public :: censored_nd_maxwell_loglikelihood
    public :: censored_nd_maxwell_nnlf
    public :: censored_nd_moyal_loglikelihood
    public :: censored_nd_moyal_nnlf
    public :: censored_nd_hypsecant_loglikelihood
    public :: censored_nd_hypsecant_nnlf
    public :: censored_nd_gibrat_loglikelihood
    public :: censored_nd_gibrat_nnlf
    public :: censored_nd_wald_loglikelihood
    public :: censored_nd_wald_nnlf
    public :: censored_nd_kstwobign_loglikelihood
    public :: censored_nd_kstwobign_nnlf
    public :: censored_nd_erlang_loglikelihood
    public :: censored_nd_erlang_nnlf
    public :: censored_nd_invgamma_loglikelihood
    public :: censored_nd_invgamma_nnlf
    public :: censored_nd_invgauss_loglikelihood
    public :: censored_nd_invgauss_nnlf
    public :: censored_nd_recipinvgauss_loglikelihood
    public :: censored_nd_recipinvgauss_nnlf
    public :: censored_nd_dgamma_loglikelihood
    public :: censored_nd_dgamma_nnlf
    public :: censored_nd_dweibull_loglikelihood
    public :: censored_nd_dweibull_nnlf
    public :: censored_nd_loggamma_loglikelihood
    public :: censored_nd_loggamma_nnlf
    public :: censored_nd_gennorm_loglikelihood
    public :: censored_nd_gennorm_nnlf
    public :: censored_nd_halfgennorm_loglikelihood
    public :: censored_nd_halfgennorm_nnlf
    public :: censored_nd_laplace_asymmetric_loglikelihood
    public :: censored_nd_laplace_asymmetric_nnlf
    public :: censored_nd_genlogistic_loglikelihood
    public :: censored_nd_genlogistic_nnlf
    public :: censored_nd_gompertz_loglikelihood
    public :: censored_nd_gompertz_nnlf
    public :: censored_nd_invweibull_loglikelihood
    public :: censored_nd_invweibull_nnlf
    public :: censored_nd_weibull_max_loglikelihood
    public :: censored_nd_weibull_max_nnlf
    public :: censored_nd_fatiguelife_loglikelihood
    public :: censored_nd_fatiguelife_nnlf
    public :: censored_nd_powerlaw_loglikelihood
    public :: censored_nd_powerlaw_nnlf
    public :: censored_nd_fisk_loglikelihood
    public :: censored_nd_fisk_nnlf
    public :: censored_nd_lomax_loglikelihood
    public :: censored_nd_lomax_nnlf
    public :: censored_nd_pareto_loglikelihood
    public :: censored_nd_pareto_nnlf
    public :: censored_nd_loglaplace_loglikelihood
    public :: censored_nd_loglaplace_nnlf
    public :: censored_nd_kappa3_loglikelihood
    public :: censored_nd_kappa3_nnlf
    public :: censored_nd_exponpow_loglikelihood
    public :: censored_nd_exponpow_nnlf
    public :: censored_nd_powernorm_loglikelihood
    public :: censored_nd_powernorm_nnlf
    public :: censored_nd_genhalflogistic_loglikelihood
    public :: censored_nd_genhalflogistic_nnlf
    public :: censored_nd_truncexpon_loglikelihood
    public :: censored_nd_truncexpon_nnlf
    public :: censored_nd_bradford_loglikelihood
    public :: censored_nd_bradford_nnlf
    public :: censored_nd_t_loglikelihood
    public :: censored_nd_t_nnlf
    public :: censored_nd_chi2_loglikelihood
    public :: censored_nd_chi2_nnlf
    public :: censored_nd_chi_loglikelihood
    public :: censored_nd_chi_nnlf
    public :: censored_nd_nakagami_loglikelihood
    public :: censored_nd_nakagami_nnlf
    public :: censored_nd_rdist_loglikelihood
    public :: censored_nd_rdist_nnlf
    public :: censored_nd_skewnorm_loglikelihood
    public :: censored_nd_skewnorm_nnlf
    public :: censored_nd_pearson3_loglikelihood
    public :: censored_nd_pearson3_nnlf
    public :: censored_nd_genextreme_loglikelihood
    public :: censored_nd_genextreme_nnlf
    public :: censored_nd_genpareto_loglikelihood
    public :: censored_nd_genpareto_nnlf
    public :: censored_nd_skewcauchy_loglikelihood
    public :: censored_nd_skewcauchy_nnlf
    public :: censored_nd_foldnorm_loglikelihood
    public :: censored_nd_foldnorm_nnlf
    public :: censored_nd_foldcauchy_loglikelihood
    public :: censored_nd_foldcauchy_nnlf
    public :: censored_nd_tukeylambda_loglikelihood
    public :: censored_nd_tukeylambda_nnlf
    public :: censored_nd_kstwo_loglikelihood
    public :: censored_nd_kstwo_nnlf
    public :: censored_nd_ksone_loglikelihood
    public :: censored_nd_ksone_nnlf
    public :: censored_nd_irwinhall_loglikelihood
    public :: censored_nd_irwinhall_nnlf
    public :: censored_nd_triang_loglikelihood
    public :: censored_nd_triang_nnlf
    public :: censored_nd_vonmises_loglikelihood
    public :: censored_nd_vonmises_nnlf
    public :: censored_nd_vonmises_line_loglikelihood
    public :: censored_nd_vonmises_line_nnlf
    public :: censored_nd_wrapcauchy_loglikelihood
    public :: censored_nd_wrapcauchy_nnlf
    public :: censored_nd_rice_loglikelihood
    public :: censored_nd_rice_nnlf
    public :: censored_nd_exponnorm_loglikelihood
    public :: censored_nd_exponnorm_nnlf
    public :: censored_nd_rel_breitwigner_loglikelihood
    public :: censored_nd_rel_breitwigner_nnlf
    public :: censored_nd_argus_loglikelihood
    public :: censored_nd_argus_nnlf
    public :: censored_nd_alpha_loglikelihood
    public :: censored_nd_alpha_nnlf
    public :: censored_nd_levy_stable_loglikelihood
    public :: censored_nd_levy_stable_nnlf
    public :: censored_nd_studentized_range_loglikelihood
    public :: censored_nd_studentized_range_nnlf
    public :: censored_nd_nct_loglikelihood
    public :: censored_nd_nct_nnlf
    public :: censored_nd_geninvgauss_loglikelihood
    public :: censored_nd_geninvgauss_nnlf
    public :: censored_nd_norminvgauss_loglikelihood
    public :: censored_nd_norminvgauss_nnlf
    public :: censored_nd_genhyperbolic_loglikelihood
    public :: censored_nd_genhyperbolic_nnlf
    public :: censored_nd_ncx2_loglikelihood
    public :: censored_nd_ncx2_nnlf
    public :: censored_nd_ncf_loglikelihood
    public :: censored_nd_ncf_nnlf
    public :: censored_nd_dpareto_lognorm_loglikelihood
    public :: censored_nd_dpareto_lognorm_nnlf
    public :: censored_nd_gausshyper_loglikelihood
    public :: censored_nd_gausshyper_nnlf
    public :: censored_nd_kappa4_loglikelihood
    public :: censored_nd_kappa4_nnlf
    public :: censored_nd_crystalball_loglikelihood
    public :: censored_nd_crystalball_nnlf
    public :: censored_nd_gengamma_loglikelihood
    public :: censored_nd_gengamma_nnlf
    public :: censored_nd_truncnorm_loglikelihood
    public :: censored_nd_truncnorm_nnlf
    public :: censored_nd_truncweibull_min_loglikelihood
    public :: censored_nd_truncweibull_min_nnlf
    public :: censored_nd_f_loglikelihood
    public :: censored_nd_f_nnlf
    public :: censored_nd_jf_skew_t_loglikelihood
    public :: censored_nd_jf_skew_t_nnlf
    public :: censored_nd_loguniform_loglikelihood
    public :: censored_nd_loguniform_nnlf
    public :: censored_nd_truncpareto_loglikelihood
    public :: censored_nd_truncpareto_nnlf
    public :: censored_nd_johnsonsb_loglikelihood
    public :: censored_nd_johnsonsb_nnlf
    public :: censored_nd_johnsonsu_loglikelihood
    public :: censored_nd_johnsonsu_nnlf
    public :: censored_nd_genexpon_loglikelihood
    public :: censored_nd_genexpon_nnlf
    public :: censored_nd_exponweib_loglikelihood
    public :: censored_nd_exponweib_nnlf
    public :: censored_nd_mielke_loglikelihood
    public :: censored_nd_mielke_nnlf
    public :: censored_nd_powerlognorm_loglikelihood
    public :: censored_nd_powerlognorm_nnlf
    public :: censored_nd_betaprime_loglikelihood
    public :: censored_nd_betaprime_nnlf
    public :: censored_nd_trapezoid_loglikelihood
    public :: censored_nd_trapezoid_nnlf
    public :: censored_nd_burr_loglikelihood
    public :: censored_nd_burr_nnlf
    public :: censored_nd_burr12_loglikelihood
    public :: censored_nd_burr12_nnlf
    type :: reduction_plan
        integer :: rank, axis, n_total, n_out, n_reduce
        integer :: dims(15), strides(15)
    end type reduction_plan

contains

    subroutine censored_nd_normal_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native normal censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite mean
        real(dp), intent(in) :: scale !! finite positive standard deviation
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            1, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_normal_loglikelihood

    subroutine censored_nd_normal_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native normal censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite mean
        real(dp), intent(in) :: scale !! finite positive standard deviation
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            1, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_normal_nnlf

    subroutine censored_nd_exponential_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native exponential censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            2, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_exponential_loglikelihood

    subroutine censored_nd_exponential_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native exponential censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            2, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_exponential_nnlf

    subroutine censored_nd_weibull_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native weibull censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive Weibull shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            3, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_weibull_loglikelihood

    subroutine censored_nd_weibull_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native weibull censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive Weibull shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            3, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_weibull_nnlf

    subroutine censored_nd_lognormal_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            s, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native lognormal censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: s !! finite positive standard deviation of log(x-loc)
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive exp(mean(log(x-loc)))
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [s, loc, scale], &
            4, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_lognormal_loglikelihood

    subroutine censored_nd_lognormal_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            s, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native lognormal censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: s !! finite positive standard deviation of log(x-loc)
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive exp(mean(log(x-loc)))
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [s, loc, scale], &
            4, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_lognormal_nnlf

    subroutine censored_nd_gamma_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native gamma censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! finite positive gamma shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive inverse rate
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, loc, scale], &
            5, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_gamma_loglikelihood

    subroutine censored_nd_gamma_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native gamma censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! finite positive gamma shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive inverse rate
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, loc, scale], &
            5, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_gamma_nnlf

    subroutine censored_nd_beta_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native beta censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! finite positive first beta shape
        real(dp), intent(in) :: b !! finite positive second beta shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive support width
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, b, loc, scale], &
            6, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_beta_loglikelihood

    subroutine censored_nd_beta_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native beta censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! finite positive first beta shape
        real(dp), intent(in) :: b !! finite positive second beta shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive support width
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, b, loc, scale], &
            6, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_beta_nnlf

    subroutine censored_nd_logistic_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native logistic censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite center
        real(dp), intent(in) :: scale !! finite positive logistic scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            7, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_logistic_loglikelihood

    subroutine censored_nd_logistic_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native logistic censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite center
        real(dp), intent(in) :: scale !! finite positive logistic scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            7, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_logistic_nnlf

    subroutine censored_nd_laplace_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native laplace censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite center
        real(dp), intent(in) :: scale !! finite positive mean absolute deviation
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            8, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_laplace_loglikelihood

    subroutine censored_nd_laplace_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native laplace censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite center
        real(dp), intent(in) :: scale !! finite positive mean absolute deviation
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            8, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_laplace_nnlf

    subroutine censored_nd_cauchy_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native cauchy censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite median
        real(dp), intent(in) :: scale !! finite positive half width at half maximum
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            9, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_cauchy_loglikelihood

    subroutine censored_nd_cauchy_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native cauchy censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite median
        real(dp), intent(in) :: scale !! finite positive half width at half maximum
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            9, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_cauchy_nnlf

    subroutine censored_nd_rayleigh_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native rayleigh censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive Rayleigh scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            10, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_rayleigh_loglikelihood

    subroutine censored_nd_rayleigh_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native rayleigh censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive Rayleigh scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            10, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_rayleigh_nnlf

    subroutine censored_nd_halfnorm_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native halfnorm censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            11, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_halfnorm_loglikelihood

    subroutine censored_nd_halfnorm_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native halfnorm censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            11, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_halfnorm_nnlf

    subroutine censored_nd_halfcauchy_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native halfcauchy censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            12, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_halfcauchy_loglikelihood

    subroutine censored_nd_halfcauchy_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native halfcauchy censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            12, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_halfcauchy_nnlf

    subroutine censored_nd_halflogistic_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native halflogistic censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            13, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_halflogistic_loglikelihood

    subroutine censored_nd_halflogistic_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native halflogistic censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            13, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_halflogistic_nnlf

    subroutine censored_nd_gumbel_r_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native gumbel_r censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            14, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_gumbel_r_loglikelihood

    subroutine censored_nd_gumbel_r_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native gumbel_r censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            14, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_gumbel_r_nnlf

    subroutine censored_nd_gumbel_l_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native gumbel_l censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            15, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_gumbel_l_loglikelihood

    subroutine censored_nd_gumbel_l_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native gumbel_l censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            15, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_gumbel_l_nnlf

    subroutine censored_nd_levy_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native levy censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            16, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_levy_loglikelihood

    subroutine censored_nd_levy_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native levy censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            16, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_levy_nnlf

    subroutine censored_nd_levy_l_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native levy_l censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite upper support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            17, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_levy_l_loglikelihood

    subroutine censored_nd_levy_l_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native levy_l censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite upper support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            17, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_levy_l_nnlf

    subroutine censored_nd_landau_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native landau censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            18, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_landau_loglikelihood

    subroutine censored_nd_landau_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native landau censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            18, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_landau_nnlf

    subroutine censored_nd_uniform_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native uniform censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive support width
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            19, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_uniform_loglikelihood

    subroutine censored_nd_uniform_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native uniform censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive support width
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            19, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_uniform_nnlf

    subroutine censored_nd_arcsine_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native arcsine censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive support width
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            20, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_arcsine_loglikelihood

    subroutine censored_nd_arcsine_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native arcsine censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive support width
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            20, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_arcsine_nnlf

    subroutine censored_nd_cosine_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native cosine censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite support center
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            21, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_cosine_loglikelihood

    subroutine censored_nd_cosine_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native cosine censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite support center
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            21, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_cosine_nnlf

    subroutine censored_nd_anglit_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native anglit censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite support center
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            22, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_anglit_loglikelihood

    subroutine censored_nd_anglit_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native anglit censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite support center
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            22, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_anglit_nnlf

    subroutine censored_nd_semicircular_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native semicircular censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite support center
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            23, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_semicircular_loglikelihood

    subroutine censored_nd_semicircular_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native semicircular censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite support center
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            23, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_semicircular_nnlf

    subroutine censored_nd_maxwell_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native maxwell censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            24, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_maxwell_loglikelihood

    subroutine censored_nd_maxwell_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native maxwell censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            24, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_maxwell_nnlf

    subroutine censored_nd_moyal_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native moyal censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            25, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_moyal_loglikelihood

    subroutine censored_nd_moyal_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native moyal censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            25, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_moyal_nnlf

    subroutine censored_nd_hypsecant_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native hypsecant censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            26, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_hypsecant_loglikelihood

    subroutine censored_nd_hypsecant_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native hypsecant censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            26, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_hypsecant_nnlf

    subroutine censored_nd_gibrat_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native gibrat censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive exp(mean(log(x-loc)))
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            27, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_gibrat_loglikelihood

    subroutine censored_nd_gibrat_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native gibrat censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive exp(mean(log(x-loc)))
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            27, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_gibrat_nnlf

    subroutine censored_nd_wald_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native wald censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            28, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_wald_loglikelihood

    subroutine censored_nd_wald_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native wald censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            28, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_wald_nnlf

    subroutine censored_nd_kstwobign_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native kstwobign censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            29, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_kstwobign_loglikelihood

    subroutine censored_nd_kstwobign_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native kstwobign censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [loc, scale], &
            29, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_kstwobign_nnlf

    subroutine censored_nd_erlang_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native erlang censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! finite positive erlang shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, loc, scale], &
            30, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_erlang_loglikelihood

    subroutine censored_nd_erlang_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native erlang censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! finite positive erlang shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, loc, scale], &
            30, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_erlang_nnlf

    subroutine censored_nd_invgamma_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native invgamma censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! finite positive invgamma shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, loc, scale], &
            31, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_invgamma_loglikelihood

    subroutine censored_nd_invgamma_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native invgamma censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! finite positive invgamma shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, loc, scale], &
            31, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_invgamma_nnlf

    subroutine censored_nd_invgauss_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            mu_shape, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native invgauss censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: mu_shape !! finite positive invgauss shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [mu_shape, loc, scale], &
            32, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_invgauss_loglikelihood

    subroutine censored_nd_invgauss_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            mu_shape, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native invgauss censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: mu_shape !! finite positive invgauss shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [mu_shape, loc, scale], &
            32, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_invgauss_nnlf

    subroutine censored_nd_recipinvgauss_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            mu_shape, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native recipinvgauss censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: mu_shape !! finite positive recipinvgauss shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [mu_shape, loc, scale], &
            33, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_recipinvgauss_loglikelihood

    subroutine censored_nd_recipinvgauss_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            mu_shape, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native recipinvgauss censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: mu_shape !! finite positive recipinvgauss shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [mu_shape, loc, scale], &
            33, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_recipinvgauss_nnlf

    subroutine censored_nd_dgamma_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native dgamma censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! finite positive dgamma shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, loc, scale], &
            34, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_dgamma_loglikelihood

    subroutine censored_nd_dgamma_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native dgamma censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! finite positive dgamma shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, loc, scale], &
            34, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_dgamma_nnlf

    subroutine censored_nd_dweibull_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native dweibull censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive dweibull shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            35, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_dweibull_loglikelihood

    subroutine censored_nd_dweibull_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native dweibull censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive dweibull shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            35, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_dweibull_nnlf

    subroutine censored_nd_loggamma_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native loggamma censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive loggamma shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            36, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_loggamma_loglikelihood

    subroutine censored_nd_loggamma_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native loggamma censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive loggamma shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            36, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_loggamma_nnlf

    subroutine censored_nd_gennorm_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            beta, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native gennorm censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: beta !! finite positive gennorm shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [beta, loc, scale], &
            37, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_gennorm_loglikelihood

    subroutine censored_nd_gennorm_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            beta, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native gennorm censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: beta !! finite positive gennorm shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [beta, loc, scale], &
            37, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_gennorm_nnlf

    subroutine censored_nd_halfgennorm_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            beta, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native halfgennorm censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: beta !! finite positive halfgennorm shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [beta, loc, scale], &
            38, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_halfgennorm_loglikelihood

    subroutine censored_nd_halfgennorm_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            beta, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native halfgennorm censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: beta !! finite positive halfgennorm shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [beta, loc, scale], &
            38, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_halfgennorm_nnlf

    subroutine censored_nd_laplace_asymmetric_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            kappa, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native laplace_asymmetric censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: kappa !! finite positive laplace_asymmetric shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [kappa, loc, scale], &
            39, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_laplace_asymmetric_loglikelihood

    subroutine censored_nd_laplace_asymmetric_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            kappa, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native laplace_asymmetric censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: kappa !! finite positive laplace_asymmetric shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [kappa, loc, scale], &
            39, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_laplace_asymmetric_nnlf

    subroutine censored_nd_genlogistic_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native genlogistic censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive genlogistic shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            40, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_genlogistic_loglikelihood

    subroutine censored_nd_genlogistic_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native genlogistic censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive genlogistic shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            40, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_genlogistic_nnlf

    subroutine censored_nd_gompertz_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native gompertz censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive gompertz shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            41, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_gompertz_loglikelihood

    subroutine censored_nd_gompertz_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native gompertz censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive gompertz shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            41, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_gompertz_nnlf

    subroutine censored_nd_invweibull_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native invweibull censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive invweibull shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            42, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_invweibull_loglikelihood

    subroutine censored_nd_invweibull_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native invweibull censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive invweibull shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            42, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_invweibull_nnlf

    subroutine censored_nd_weibull_max_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native weibull_max censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive weibull_max shape
        real(dp), intent(in) :: loc !! finite upper support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            43, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_weibull_max_loglikelihood

    subroutine censored_nd_weibull_max_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native weibull_max censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive weibull_max shape
        real(dp), intent(in) :: loc !! finite upper support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            43, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_weibull_max_nnlf

    subroutine censored_nd_fatiguelife_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native fatiguelife censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive fatiguelife shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            44, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_fatiguelife_loglikelihood

    subroutine censored_nd_fatiguelife_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native fatiguelife censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive fatiguelife shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            44, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_fatiguelife_nnlf

    subroutine censored_nd_powerlaw_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native powerlaw censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! finite positive powerlaw shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, loc, scale], &
            45, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_powerlaw_loglikelihood

    subroutine censored_nd_powerlaw_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native powerlaw censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! finite positive powerlaw shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, loc, scale], &
            45, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_powerlaw_nnlf

    subroutine censored_nd_fisk_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native fisk censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive fisk shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            46, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_fisk_loglikelihood

    subroutine censored_nd_fisk_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native fisk censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive fisk shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            46, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_fisk_nnlf

    subroutine censored_nd_lomax_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native lomax censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive lomax shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            47, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_lomax_loglikelihood

    subroutine censored_nd_lomax_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native lomax censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive lomax shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            47, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_lomax_nnlf

    subroutine censored_nd_pareto_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native pareto censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: b !! finite positive pareto shape
        real(dp), intent(in) :: loc !! finite support shift; lower support edge is loc+scale
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [b, loc, scale], &
            48, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_pareto_loglikelihood

    subroutine censored_nd_pareto_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native pareto censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: b !! finite positive pareto shape
        real(dp), intent(in) :: loc !! finite support shift; lower support edge is loc+scale
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [b, loc, scale], &
            48, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_pareto_nnlf

    subroutine censored_nd_loglaplace_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native loglaplace censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive loglaplace shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            49, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_loglaplace_loglikelihood

    subroutine censored_nd_loglaplace_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native loglaplace censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive loglaplace shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            49, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_loglaplace_nnlf

    subroutine censored_nd_kappa3_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native kappa3 censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! finite positive kappa3 shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, loc, scale], &
            50, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_kappa3_loglikelihood

    subroutine censored_nd_kappa3_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native kappa3 censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! finite positive kappa3 shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, loc, scale], &
            50, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_kappa3_nnlf

    subroutine censored_nd_exponpow_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native exponpow censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: b !! finite positive exponpow shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [b, loc, scale], &
            51, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_exponpow_loglikelihood

    subroutine censored_nd_exponpow_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native exponpow censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: b !! finite positive exponpow shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [b, loc, scale], &
            51, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_exponpow_nnlf

    subroutine censored_nd_powernorm_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native powernorm censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive powernorm shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            52, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_powernorm_loglikelihood

    subroutine censored_nd_powernorm_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native powernorm censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive powernorm shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            52, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_powernorm_nnlf

    subroutine censored_nd_genhalflogistic_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native genhalflogistic censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive genhalflogistic shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            53, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_genhalflogistic_loglikelihood

    subroutine censored_nd_genhalflogistic_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native genhalflogistic censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive genhalflogistic shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            53, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_genhalflogistic_nnlf

    subroutine censored_nd_truncexpon_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native truncexpon censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: b !! finite positive truncexpon shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [b, loc, scale], &
            54, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_truncexpon_loglikelihood

    subroutine censored_nd_truncexpon_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native truncexpon censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: b !! finite positive truncexpon shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [b, loc, scale], &
            54, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_truncexpon_nnlf

    subroutine censored_nd_bradford_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native bradford censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive bradford shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            55, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_bradford_loglikelihood

    subroutine censored_nd_bradford_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native bradford censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive bradford shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            55, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_bradford_nnlf

    subroutine censored_nd_t_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            df, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native t censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: df !! degrees of freedom in [2*tiny,1e6], or +infinity
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [df, loc, scale], &
            56, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_t_loglikelihood

    subroutine censored_nd_t_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            df, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native t censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: df !! degrees of freedom in [2*tiny,1e6], or +infinity
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [df, loc, scale], &
            56, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_t_nnlf

    subroutine censored_nd_chi2_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            df, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native chi2 censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: df !! degrees of freedom in (0,2e6], with positive fl(df/2)
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [df, loc, scale], &
            57, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_chi2_loglikelihood

    subroutine censored_nd_chi2_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            df, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native chi2 censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: df !! degrees of freedom in (0,2e6], with positive fl(df/2)
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [df, loc, scale], &
            57, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_chi2_nnlf

    subroutine censored_nd_chi_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            df, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native chi censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: df !! degrees of freedom in (0,2e6], with positive fl(df/2)
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [df, loc, scale], &
            58, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_chi_loglikelihood

    subroutine censored_nd_chi_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            df, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native chi censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: df !! degrees of freedom in (0,2e6], with positive fl(df/2)
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [df, loc, scale], &
            58, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_chi_nnlf

    subroutine censored_nd_nakagami_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            nu_shape, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native nakagami censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: nu_shape !! Nakagami shape in (0,1e6]
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [nu_shape, loc, scale], &
            59, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_nakagami_loglikelihood

    subroutine censored_nd_nakagami_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            nu_shape, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native nakagami censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: nu_shape !! Nakagami shape in (0,1e6]
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [nu_shape, loc, scale], &
            59, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_nakagami_nnlf

    subroutine censored_nd_rdist_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native rdist censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! positive finite symmetric-beta shape, at most 1e6
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            60, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_rdist_loglikelihood

    subroutine censored_nd_rdist_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native rdist censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! positive finite symmetric-beta shape, at most 1e6
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            60, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_rdist_nnlf

    subroutine censored_nd_skewnorm_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native skewnorm censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! skewness in [-10,10]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, loc, scale], &
            61, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_skewnorm_loglikelihood

    subroutine censored_nd_skewnorm_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native skewnorm censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! skewness in [-10,10]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, loc, scale], &
            61, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_skewnorm_nnlf

    subroutine censored_nd_pearson3_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            skew, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native pearson3 censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: skew !! skewness; normal if abs(skew)<1.6e-5, otherwise 0.002<=abs(skew)<=2000
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [skew, loc, scale], &
            62, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_pearson3_loglikelihood

    subroutine censored_nd_pearson3_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            skew, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native pearson3 censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: skew !! skewness; normal if abs(skew)<1.6e-5, otherwise 0.002<=abs(skew)<=2000
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [skew, loc, scale], &
            62, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_pearson3_nnlf

    subroutine censored_nd_genextreme_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native genextreme censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! GEV shape in [-100,100], zero or absolute value at least 1e-6
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            63, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_genextreme_loglikelihood

    subroutine censored_nd_genextreme_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native genextreme censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! GEV shape in [-100,100], zero or absolute value at least 1e-6
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            63, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_genextreme_nnlf

    subroutine censored_nd_genpareto_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native genpareto censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite generalized Pareto shape, including zero
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            64, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_genpareto_loglikelihood

    subroutine censored_nd_genpareto_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native genpareto censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite generalized Pareto shape, including zero
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            64, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_genpareto_nnlf

    subroutine censored_nd_skewcauchy_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native skewcauchy censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! skewness, strictly between -1 and 1
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, loc, scale], &
            65, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_skewcauchy_loglikelihood

    subroutine censored_nd_skewcauchy_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native skewcauchy censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! skewness, strictly between -1 and 1
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, loc, scale], &
            65, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_skewcauchy_nnlf

    subroutine censored_nd_foldnorm_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native foldnorm censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            66, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_foldnorm_loglikelihood

    subroutine censored_nd_foldnorm_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native foldnorm censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            66, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_foldnorm_nnlf

    subroutine censored_nd_foldcauchy_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native foldcauchy censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            67, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_foldcauchy_loglikelihood

    subroutine censored_nd_foldcauchy_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native foldcauchy censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            67, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_foldcauchy_nnlf

    subroutine censored_nd_tukeylambda_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            lam, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native tukeylambda censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: lam !! shape in [-5,5], zero or abs(lam) >= 1e-6
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [lam, loc, scale], &
            68, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_tukeylambda_loglikelihood

    subroutine censored_nd_tukeylambda_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            lam, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native tukeylambda censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: lam !! shape in [-5,5], zero or abs(lam) >= 1e-6
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [lam, loc, scale], &
            68, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_tukeylambda_nnlf

    subroutine censored_nd_kstwo_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            n, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native kstwo censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: n !! integer sample size in [1,32]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [n, loc, scale], &
            69, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_kstwo_loglikelihood

    subroutine censored_nd_kstwo_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            n, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native kstwo censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: n !! integer sample size in [1,32]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [n, loc, scale], &
            69, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_kstwo_nnlf

    subroutine censored_nd_ksone_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            n, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native ksone censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: n !! integer sample size in [1,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [n, loc, scale], &
            70, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_ksone_loglikelihood

    subroutine censored_nd_ksone_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            n, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native ksone censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: n !! integer sample size in [1,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [n, loc, scale], &
            70, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_ksone_nnlf

    subroutine censored_nd_irwinhall_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            n, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native irwinhall censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: n !! integer number of uniforms in [1,32]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [n, loc, scale], &
            71, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_irwinhall_loglikelihood

    subroutine censored_nd_irwinhall_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            n, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native irwinhall censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: n !! integer number of uniforms in [1,32]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [n, loc, scale], &
            71, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_irwinhall_nnlf

    subroutine censored_nd_triang_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native triang censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite standardized mode in [0,1]
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            72, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_triang_loglikelihood

    subroutine censored_nd_triang_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native triang censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite standardized mode in [0,1]
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            72, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_triang_nnlf

    subroutine censored_nd_vonmises_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            kappa, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native vonmises censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: kappa !! concentration in [0,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [kappa, loc, scale], &
            73, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_vonmises_loglikelihood

    subroutine censored_nd_vonmises_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            kappa, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native vonmises censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: kappa !! concentration in [0,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [kappa, loc, scale], &
            73, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_vonmises_nnlf

    subroutine censored_nd_vonmises_line_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            kappa, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native vonmises_line censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: kappa !! concentration in [0,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [kappa, loc, scale], &
            74, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_vonmises_line_loglikelihood

    subroutine censored_nd_vonmises_line_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            kappa, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native vonmises_line censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: kappa !! concentration in [0,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [kappa, loc, scale], &
            74, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_vonmises_line_nnlf

    subroutine censored_nd_wrapcauchy_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native wrapcauchy censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! concentration in (0,0.99]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            75, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_wrapcauchy_loglikelihood

    subroutine censored_nd_wrapcauchy_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native wrapcauchy censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! concentration in (0,0.99]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, loc, scale], &
            75, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_wrapcauchy_nnlf

    subroutine censored_nd_rice_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native rice censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: b !! Rice shape in [0,10]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [b, loc, scale], &
            76, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_rice_loglikelihood

    subroutine censored_nd_rice_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native rice censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: b !! Rice shape in [0,10]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [b, loc, scale], &
            76, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_rice_nnlf

    subroutine censored_nd_exponnorm_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            k, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native exponnorm censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: k !! normal-exponential scale ratio in [0.01,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [k, loc, scale], &
            77, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_exponnorm_loglikelihood

    subroutine censored_nd_exponnorm_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            k, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native exponnorm censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: k !! normal-exponential scale ratio in [0.01,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [k, loc, scale], &
            77, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_exponnorm_nnlf

    subroutine censored_nd_rel_breitwigner_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            rho, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native rel_breitwigner censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: rho !! resonance-to-width ratio in [0.1,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [rho, loc, scale], &
            78, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_rel_breitwigner_loglikelihood

    subroutine censored_nd_rel_breitwigner_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            rho, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native rel_breitwigner censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: rho !! resonance-to-width ratio in [0.1,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [rho, loc, scale], &
            78, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_rel_breitwigner_nnlf

    subroutine censored_nd_argus_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            chi, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native argus censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: chi !! positive ARGUS shape in [1e-6,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [chi, loc, scale], &
            79, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_argus_loglikelihood

    subroutine censored_nd_argus_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            chi, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native argus censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: chi !! positive ARGUS shape in [1e-6,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [chi, loc, scale], &
            79, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_argus_nnlf

    subroutine censored_nd_alpha_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native alpha censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! positive alpha shape in [1e-6,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, loc, scale], &
            80, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_alpha_loglikelihood

    subroutine censored_nd_alpha_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native alpha censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! positive alpha shape in [1e-6,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, loc, scale], &
            80, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_alpha_nnlf

    subroutine censored_nd_levy_stable_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            alpha, beta, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native levy_stable censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: alpha !! stability shape; see documented supported subsets
        real(dp), intent(in) :: beta !! S1 skewness in [-1,1], subject to subset limits
        real(dp), intent(in) :: loc !! finite S1 location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [alpha, beta, loc, scale], &
            81, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_levy_stable_loglikelihood

    subroutine censored_nd_levy_stable_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            alpha, beta, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native levy_stable censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: alpha !! stability shape; see documented supported subsets
        real(dp), intent(in) :: beta !! S1 skewness in [-1,1], subject to subset limits
        real(dp), intent(in) :: loc !! finite S1 location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [alpha, beta, loc, scale], &
            81, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_levy_stable_nnlf

    subroutine censored_nd_studentized_range_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            k, df, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native studentized_range censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: k !! number of means in [2,100]
        real(dp), intent(in) :: df !! degrees of freedom: [1,100] or >=100000 (asymptotic)
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [k, df, loc, scale], &
            82, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_studentized_range_loglikelihood

    subroutine censored_nd_studentized_range_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            k, df, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native studentized_range censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: k !! number of means in [2,100]
        real(dp), intent(in) :: df !! degrees of freedom: [1,100] or >=100000 (asymptotic)
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [k, df, loc, scale], &
            82, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_studentized_range_nnlf

    subroutine censored_nd_nct_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            df, nc, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native nct censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: df !! degrees of freedom in [0.5,100]
        real(dp), intent(in) :: nc !! noncentrality in [-10,10]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [df, nc, loc, scale], &
            83, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_nct_loglikelihood

    subroutine censored_nd_nct_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            df, nc, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native nct censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: df !! degrees of freedom in [0.5,100]
        real(dp), intent(in) :: nc !! noncentrality in [-10,10]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [df, nc, loc, scale], &
            83, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_nct_nnlf

    subroutine censored_nd_geninvgauss_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            p, b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native geninvgauss censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: p !! order shape in [-5,5]
        real(dp), intent(in) :: b !! positive shape in [0.5,10]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [p, b, loc, scale], &
            84, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_geninvgauss_loglikelihood

    subroutine censored_nd_geninvgauss_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            p, b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native geninvgauss censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: p !! order shape in [-5,5]
        real(dp), intent(in) :: b !! positive shape in [0.5,10]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [p, b, loc, scale], &
            84, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_geninvgauss_nnlf

    subroutine censored_nd_norminvgauss_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native norminvgauss censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! tail shape in [0.5,10]
        real(dp), intent(in) :: b !! skew shape with abs(b) <= 0.8*a
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, b, loc, scale], &
            85, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_norminvgauss_loglikelihood

    subroutine censored_nd_norminvgauss_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native norminvgauss censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! tail shape in [0.5,10]
        real(dp), intent(in) :: b !! skew shape with abs(b) <= 0.8*a
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, b, loc, scale], &
            85, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_norminvgauss_nnlf

    subroutine censored_nd_genhyperbolic_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            p, a, b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native genhyperbolic censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: p !! order shape in [-5,5]
        real(dp), intent(in) :: a !! tail shape in [0.5,10]
        real(dp), intent(in) :: b !! skew shape with abs(b) <= 0.8*a
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [p, a, b, loc, scale], &
            86, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_genhyperbolic_loglikelihood

    subroutine censored_nd_genhyperbolic_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            p, a, b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native genhyperbolic censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: p !! order shape in [-5,5]
        real(dp), intent(in) :: a !! tail shape in [0.5,10]
        real(dp), intent(in) :: b !! skew shape with abs(b) <= 0.8*a
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [p, a, b, loc, scale], &
            86, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_genhyperbolic_nnlf

    subroutine censored_nd_ncx2_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            df, nc, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native ncx2 censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: df !! degrees of freedom in [0.1,2000]
        real(dp), intent(in) :: nc !! noncentrality in [0,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [df, nc, loc, scale], &
            87, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_ncx2_loglikelihood

    subroutine censored_nd_ncx2_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            df, nc, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native ncx2 censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: df !! degrees of freedom in [0.1,2000]
        real(dp), intent(in) :: nc !! noncentrality in [0,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [df, nc, loc, scale], &
            87, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_ncx2_nnlf

    subroutine censored_nd_ncf_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            dfn, dfd, nc, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native ncf censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: dfn !! degrees of freedom in [0.1,2000]
        real(dp), intent(in) :: dfd !! degrees of freedom in [0.1,2000]
        real(dp), intent(in) :: nc !! noncentrality in [0,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [dfn, dfd, nc, loc, scale], &
            88, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_ncf_loglikelihood

    subroutine censored_nd_ncf_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            dfn, dfd, nc, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native ncf censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: dfn !! degrees of freedom in [0.1,2000]
        real(dp), intent(in) :: dfd !! degrees of freedom in [0.1,2000]
        real(dp), intent(in) :: nc !! noncentrality in [0,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [dfn, dfd, nc, loc, scale], &
            88, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_ncf_nnlf

    subroutine censored_nd_dpareto_lognorm_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            u, s, a, b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native dpareto_lognorm censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: u !! lognormal location shape in [-100,100]
        real(dp), intent(in) :: s !! lognormal scale shape in [0.01,10]
        real(dp), intent(in) :: a !! upper-Pareto shape in [0.01,100]
        real(dp), intent(in) :: b !! lower-Pareto shape in [0.01,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [u, s, a, b, loc, scale], &
            89, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_dpareto_lognorm_loglikelihood

    subroutine censored_nd_dpareto_lognorm_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            u, s, a, b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native dpareto_lognorm censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: u !! lognormal location shape in [-100,100]
        real(dp), intent(in) :: s !! lognormal scale shape in [0.01,10]
        real(dp), intent(in) :: a !! upper-Pareto shape in [0.01,100]
        real(dp), intent(in) :: b !! lower-Pareto shape in [0.01,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [u, s, a, b, loc, scale], &
            89, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_dpareto_lognorm_nnlf

    subroutine censored_nd_gausshyper_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, b, c, z, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native gausshyper censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! first beta shape in [0.1,20]
        real(dp), intent(in) :: b !! second beta shape in [0.1,20]
        real(dp), intent(in) :: c !! tilt exponent in [-10,10]
        real(dp), intent(in) :: z !! tilt parameter in [-0.5,10]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, b, c, z, loc, scale], &
            90, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_gausshyper_loglikelihood

    subroutine censored_nd_gausshyper_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, b, c, z, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native gausshyper censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! first beta shape in [0.1,20]
        real(dp), intent(in) :: b !! second beta shape in [0.1,20]
        real(dp), intent(in) :: c !! tilt exponent in [-10,10]
        real(dp), intent(in) :: z !! tilt parameter in [-0.5,10]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, b, c, z, loc, scale], &
            90, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_gausshyper_nnlf

    subroutine censored_nd_kappa4_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            h, k, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native kappa4 censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: h !! first kappa shape in [-10,10], zero or absolute value at least 1e-6
        real(dp), intent(in) :: k !! second kappa shape in [-10,10], zero or absolute value at least 1e-6
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [h, k, loc, scale], &
            91, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_kappa4_loglikelihood

    subroutine censored_nd_kappa4_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            h, k, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native kappa4 censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: h !! first kappa shape in [-10,10], zero or absolute value at least 1e-6
        real(dp), intent(in) :: k !! second kappa shape in [-10,10], zero or absolute value at least 1e-6
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [h, k, loc, scale], &
            91, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_kappa4_nnlf

    subroutine censored_nd_crystalball_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            beta, m, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native crystalball censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: beta !! positive transition magnitude in [1e-6,100]
        real(dp), intent(in) :: m !! power-law exponent in (1,1e6]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [beta, m, loc, scale], &
            92, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_crystalball_loglikelihood

    subroutine censored_nd_crystalball_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            beta, m, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native crystalball censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: beta !! positive transition magnitude in [1e-6,100]
        real(dp), intent(in) :: m !! power-law exponent in (1,1e6]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [beta, m, loc, scale], &
            92, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_crystalball_nnlf

    subroutine censored_nd_gengamma_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native gengamma censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! gamma shape in [tiny,1e6]
        real(dp), intent(in) :: c !! signed power with 1e-6 <= abs(c) <= 1e6
        real(dp), intent(in) :: loc !! finite parent location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, c, loc, scale], &
            93, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_gengamma_loglikelihood

    subroutine censored_nd_gengamma_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native gengamma censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! gamma shape in [tiny,1e6]
        real(dp), intent(in) :: c !! signed power with 1e-6 <= abs(c) <= 1e6
        real(dp), intent(in) :: loc !! finite parent location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, c, loc, scale], &
            93, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_gengamma_nnlf

    subroutine censored_nd_truncnorm_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native truncnorm censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! finite standardized lower bound in [-100,100], less than b
        real(dp), intent(in) :: b !! finite standardized upper bound in [-100,100], greater than a
        real(dp), intent(in) :: loc !! finite parent location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, b, loc, scale], &
            94, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_truncnorm_loglikelihood

    subroutine censored_nd_truncnorm_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native truncnorm censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! finite standardized lower bound in [-100,100], less than b
        real(dp), intent(in) :: b !! finite standardized upper bound in [-100,100], greater than a
        real(dp), intent(in) :: loc !! finite parent location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, b, loc, scale], &
            94, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_truncnorm_nnlf

    subroutine censored_nd_truncweibull_min_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, a, b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native truncweibull_min censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! Weibull shape in [1e-6,1e6]
        real(dp), intent(in) :: a !! finite nonnegative standardized lower bound, less than b
        real(dp), intent(in) :: b !! finite standardized upper bound greater than a
        real(dp), intent(in) :: loc !! finite parent location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, a, b, loc, scale], &
            95, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_truncweibull_min_loglikelihood

    subroutine censored_nd_truncweibull_min_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, a, b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native truncweibull_min censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! Weibull shape in [1e-6,1e6]
        real(dp), intent(in) :: a !! finite nonnegative standardized lower bound, less than b
        real(dp), intent(in) :: b !! finite standardized upper bound greater than a
        real(dp), intent(in) :: loc !! finite parent location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, a, b, loc, scale], &
            95, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_truncweibull_min_nnlf

    subroutine censored_nd_f_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            dfn, dfd, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native f censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: dfn !! numerator degrees >=2*tiny; dfn+dfd <=2e6
        real(dp), intent(in) :: dfd !! denominator degrees >=2*tiny; dfn+dfd <=2e6
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [dfn, dfd, loc, scale], &
            96, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_f_loglikelihood

    subroutine censored_nd_f_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            dfn, dfd, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native f censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: dfn !! numerator degrees >=2*tiny; dfn+dfd <=2e6
        real(dp), intent(in) :: dfd !! denominator degrees >=2*tiny; dfn+dfd <=2e6
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [dfn, dfd, loc, scale], &
            96, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_f_nnlf

    subroutine censored_nd_jf_skew_t_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native jf_skew_t censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! first beta shape >=tiny; a+b <=1e6
        real(dp), intent(in) :: b !! second beta shape >=tiny; a+b <=1e6
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, b, loc, scale], &
            97, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_jf_skew_t_loglikelihood

    subroutine censored_nd_jf_skew_t_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native jf_skew_t censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! first beta shape >=tiny; a+b <=1e6
        real(dp), intent(in) :: b !! second beta shape >=tiny; a+b <=1e6
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, b, loc, scale], &
            97, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_jf_skew_t_nnlf

    subroutine censored_nd_loguniform_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native loguniform censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! positive finite lower shape, less than b
        real(dp), intent(in) :: b !! finite upper shape, greater than a
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, b, loc, scale], &
            98, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_loguniform_loglikelihood

    subroutine censored_nd_loguniform_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native loguniform censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! positive finite lower shape, less than b
        real(dp), intent(in) :: b !! finite upper shape, greater than a
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, b, loc, scale], &
            98, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_loguniform_nnlf

    subroutine censored_nd_truncpareto_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            b, c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native truncpareto censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: b !! finite nonzero power, either sign
        real(dp), intent(in) :: c !! finite upper cutoff, greater than one
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [b, c, loc, scale], &
            99, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_truncpareto_loglikelihood

    subroutine censored_nd_truncpareto_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            b, c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native truncpareto censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: b !! finite nonzero power, either sign
        real(dp), intent(in) :: c !! finite upper cutoff, greater than one
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [b, c, loc, scale], &
            99, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_truncpareto_nnlf

    subroutine censored_nd_johnsonsb_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native johnsonsb censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! finite normal-logit shift
        real(dp), intent(in) :: b !! positive finite normal-logit scale
        real(dp), intent(in) :: loc !! finite lower support edge
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, b, loc, scale], &
            100, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_johnsonsb_loglikelihood

    subroutine censored_nd_johnsonsb_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native johnsonsb censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! finite normal-logit shift
        real(dp), intent(in) :: b !! positive finite normal-logit scale
        real(dp), intent(in) :: loc !! finite lower support edge
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, b, loc, scale], &
            100, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_johnsonsb_nnlf

    subroutine censored_nd_johnsonsu_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native johnsonsu censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! finite first Johnson shape
        real(dp), intent(in) :: b !! positive finite Johnson scale shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, b, loc, scale], &
            101, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_johnsonsu_loglikelihood

    subroutine censored_nd_johnsonsu_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native johnsonsu censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! finite first Johnson shape
        real(dp), intent(in) :: b !! positive finite Johnson scale shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, b, loc, scale], &
            101, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_johnsonsu_nnlf

    subroutine censored_nd_genexpon_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, b, c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native genexpon censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! positive finite baseline rate
        real(dp), intent(in) :: b !! positive finite additional rate
        real(dp), intent(in) :: c !! positive finite rate-transition parameter
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, b, c, loc, scale], &
            102, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_genexpon_loglikelihood

    subroutine censored_nd_genexpon_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, b, c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native genexpon censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! positive finite baseline rate
        real(dp), intent(in) :: b !! positive finite additional rate
        real(dp), intent(in) :: c !! positive finite rate-transition parameter
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, b, c, loc, scale], &
            102, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_genexpon_nnlf

    subroutine censored_nd_exponweib_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native exponweib censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! positive finite exponentiation shape
        real(dp), intent(in) :: c !! positive finite Weibull shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, c, loc, scale], &
            103, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_exponweib_loglikelihood

    subroutine censored_nd_exponweib_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, c, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native exponweib censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! positive finite exponentiation shape
        real(dp), intent(in) :: c !! positive finite Weibull shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, c, loc, scale], &
            103, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_exponweib_nnlf

    subroutine censored_nd_mielke_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            k, s, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native mielke censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: k !! positive finite first shape
        real(dp), intent(in) :: s !! positive finite second shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [k, s, loc, scale], &
            104, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_mielke_loglikelihood

    subroutine censored_nd_mielke_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            k, s, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native mielke censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: k !! positive finite first shape
        real(dp), intent(in) :: s !! positive finite second shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [k, s, loc, scale], &
            104, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_mielke_nnlf

    subroutine censored_nd_powerlognorm_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, s, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native powerlognorm censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! positive finite normal power
        real(dp), intent(in) :: s !! positive finite lognormal shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, s, loc, scale], &
            105, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_powerlognorm_loglikelihood

    subroutine censored_nd_powerlognorm_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, s, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native powerlognorm censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! positive finite normal power
        real(dp), intent(in) :: s !! positive finite lognormal shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, s, loc, scale], &
            105, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_powerlognorm_nnlf

    subroutine censored_nd_betaprime_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native betaprime censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! finite positive first shape
        real(dp), intent(in) :: b !! finite positive second shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, b, loc, scale], &
            106, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_betaprime_loglikelihood

    subroutine censored_nd_betaprime_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            a, b, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native betaprime censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: a !! finite positive first shape
        real(dp), intent(in) :: b !! finite positive second shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [a, b, loc, scale], &
            106, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_betaprime_nnlf

    subroutine censored_nd_trapezoid_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, d, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native trapezoid censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite plateau start in [0,1]
        real(dp), intent(in) :: d !! finite plateau end in [c,1]
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, d, loc, scale], &
            107, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_trapezoid_loglikelihood

    subroutine censored_nd_trapezoid_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, d, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native trapezoid censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite plateau start in [0,1]
        real(dp), intent(in) :: d !! finite plateau end in [c,1]
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, d, loc, scale], &
            107, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_trapezoid_nnlf

    subroutine censored_nd_burr_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, d, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native burr censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive first shape
        real(dp), intent(in) :: d !! finite positive second shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, d, loc, scale], &
            108, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_burr_loglikelihood

    subroutine censored_nd_burr_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, d, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native burr censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive first shape
        real(dp), intent(in) :: d !! finite positive second shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, d, loc, scale], &
            108, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_burr_nnlf

    subroutine censored_nd_burr12_loglikelihood( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, d, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native burr12 censored loglikelihood by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive first shape
        real(dp), intent(in) :: d !! finite positive second shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, d, loc, scale], &
            109, .false., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_burr12_loglikelihood

    subroutine censored_nd_burr12_nnlf( &
            uncensored, left, right, lower, upper, dims_u, dims_l, dims_r, dims_i, &
            c, d, loc, scale, axis, keepdims, values, out_shape, rank_out, status)
        !! SciFort extension: native burr12 censored nnlf by axis.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! @dimension ndim = size(dims_u)
        !! @dimension nout = size(values)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require ndim >= 0
        !! @require nout >= 0
        !! Require 1<=ndim<=15; each nonnegative shape product equals its group length.
        !! Group shapes share retained extents; reduced extents may differ. All empties allowed.
        !! lower and upper share dims_i and ni. Each slice total count must fit default integer.
        !! nout equals the retained product, or one for axis=0; products must not overflow.
        !! out_shape has ndim entries, meaningful through rank_out then padded with zeros.
        !! On failure outputs are not usable; status retains the vector adapter contract.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); paired interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); paired interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (ndim); nonnegative uncensored extents
        integer, intent(in) :: dims_l(:) !! shape (ndim); nonnegative left extents
        integer, intent(in) :: dims_r(:) !! shape (ndim); nonnegative right extents
        integer, intent(in) :: dims_i(:) !! shape (ndim); nonnegative interval extents
        real(dp), intent(in) :: c !! finite positive first shape
        real(dp), intent(in) :: d !! finite positive second shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: axis !! zero for all elements, otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops reduced axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters

        call reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, [c, d, loc, scale], &
            109, .true., axis, keepdims, &
            values, out_shape, rank_out, status)
    end subroutine censored_nd_burr12_nnlf

    subroutine reduce_censored(uncensored, left, right, lower, upper, &
            dims_u, dims_l, dims_r, dims_i, parameters, family, negative, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! r=size(dims_u) in [1,15]; other dims and out_shape have r entries.
        !! Group lengths nu,nl,nr,ni are independent and may be zero; upper has ni entries.
        !! Each group product matches its length; retained extents match across groups.
        !! q=size(parameters) matches the reviewed family dispatch; no optional parameters.
        !! nout=size(values) is exactly the retained product, or one for all elements.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); packed exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); packed left censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); packed right censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); packed interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); packed interval upper endpoints
        integer, intent(in) :: dims_u(:) !! shape (r); nonnegative exact-data extents
        integer, intent(in) :: dims_l(:) !! shape (r); nonnegative left-data extents
        integer, intent(in) :: dims_r(:) !! shape (r); nonnegative right-data extents
        integer, intent(in) :: dims_i(:) !! shape (r); nonnegative paired-interval extents
        real(dp), intent(in) :: parameters(:) !! shape (q); scalar model parameters in family order
        integer, intent(in) :: family !! private selector in [1,109]
        logical, intent(in) :: negative !! true for NNLF, false for log likelihood
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,r]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results, unusable on failure
        integer, intent(out) :: out_shape(:) !! shape (r); result extents then zero padding
        integer, intent(out) :: rank_out !! meaningful result rank; zero for a scalar
        integer, intent(out) :: status !! 0 evaluated; 1 shape/count; 2 options/data/parameters
        type(reduction_plan) :: plans(4)
        integer :: shape_work(size(out_shape)), rank_work, i, j
        integer(int64) :: combined
        real(dp), allocatable :: u(:), l(:), r(:), a(:), b(:)

        values = quiet_nan(0.0_dp)
        status = 1
        rank_out = 0
        out_shape = 0
        if (size(lower) /= size(upper)) return
        call prepare_plan(size(uncensored), dims_u, axis, keepdims, size(values), &
            out_shape, rank_out, status, plans(1))
        if (status /= 0) return
        call prepare_plan(size(left), dims_l, axis, keepdims, size(values), &
            shape_work, rank_work, status, plans(2))
        if (status /= 0) return
        status = 1
        if (rank_work /= rank_out .or. any(shape_work /= out_shape)) return
        call prepare_plan(size(right), dims_r, axis, keepdims, size(values), &
            shape_work, rank_work, status, plans(3))
        if (status /= 0) return
        status = 1
        if (rank_work /= rank_out .or. any(shape_work /= out_shape)) return
        call prepare_plan(size(lower), dims_i, axis, keepdims, size(values), &
            shape_work, rank_work, status, plans(4))
        if (status /= 0) return
        status = 1
        if (rank_work /= rank_out .or. any(shape_work /= out_shape)) return
        combined = 0_int64
        do j = 1, 4
            if (axis == 0) then
                combined = combined + int(plans(j)%n_total, int64)
            else
                combined = combined + int(plans(j)%n_reduce, int64)
            end if
        end do
        if (combined > int(huge(0), int64)) return
        status = 0
        do i = 0, size(values)-1
            call gather_sample(uncensored, plans(1), i, u)
            call gather_sample(left, plans(2), i, l)
            call gather_sample(right, plans(3), i, r)
            call gather_sample(lower, plans(4), i, a)
            call gather_sample(upper, plans(4), i, b)
            call evaluate_slice(u, l, r, a, b, parameters, family, negative, values(i+1), status)
            if (status /= 0) then
                values = quiet_nan(0.0_dp)
                return
            end if
        end do
    end subroutine reduce_censored

    subroutine gather_sample(flat, plan, output_index, sample)
        !! n=size(flat)=plan%n_total; plan is validated, output_index in [0,plan%n_out-1].
        !! q=n for all elements, otherwise q=plan%n_reduce; n and q may be zero.
        real(dp), intent(in) :: flat(:) !! shape (n); packed observations for one group
        type(reduction_plan), intent(in) :: plan !! validated extents, counts and strides
        integer, intent(in) :: output_index !! zero-based retained-element index
        real(dp), allocatable, intent(out) :: sample(:) !! shape (q); copied slice, allocated here
        integer, allocatable :: indices(:)

        if (plan%axis == 0) then
            sample = flat
        else if (plan%n_total == 0) then
            allocate(sample(0))
        else
            allocate(indices(plan%n_reduce))
            call slice_indices(plan, output_index, indices)
            sample = flat(indices)
        end if
    end subroutine gather_sample

    subroutine evaluate_slice(u, l, r, a, b, parameters, family, negative, value, status)
        !! nu=size(u), nl=size(l), nr=size(r), ni=size(a)=size(b); groups may be empty.
        !! q=size(parameters) matches family; all lengths and their sum fit default integer.
        real(dp), intent(in) :: u(:) !! shape (nu); exact observations
        real(dp), intent(in) :: l(:) !! shape (nl); left censoring limits
        real(dp), intent(in) :: r(:) !! shape (nr); right censoring limits
        real(dp), intent(in) :: a(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: b(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: parameters(:) !! shape (q); model values in family order
        integer, intent(in) :: family !! private selector in [1,109]
        logical, intent(in) :: negative !! true for NNLF, false for log likelihood
        real(dp), intent(out) :: value !! native likelihood result or quiet NaN
        integer, intent(out) :: status !! existing vector adapter evaluation status

        status = 1
        value = quiet_nan(0.0_dp)
        select case (family)
        case (1)
            if (negative) then
                call censored_normal_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            else
                call censored_normal_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            end if
        case (2)
            if (negative) then
                call censored_exponential_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            else
                call censored_exponential_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            end if
        case (3)
            if (negative) then
                call censored_weibull_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_weibull_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (4)
            if (negative) then
                call censored_lognormal_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_lognormal_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (5)
            if (negative) then
                call censored_gamma_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_gamma_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (6)
            if (negative) then
                call censored_beta_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call censored_beta_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case (7)
            if (negative) then
                call censored_logistic_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            else
                call censored_logistic_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            end if
        case (8)
            if (negative) then
                call censored_laplace_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            else
                call censored_laplace_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            end if
        case (9)
            if (negative) then
                call censored_cauchy_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            else
                call censored_cauchy_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            end if
        case (10)
            if (negative) then
                call censored_rayleigh_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            else
                call censored_rayleigh_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            end if
        case (11)
            if (negative) then
                call censored_halfnorm_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            else
                call censored_halfnorm_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            end if
        case (12)
            if (negative) then
                call censored_halfcauchy_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            else
                call censored_halfcauchy_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            end if
        case (13)
            if (negative) then
                call censored_halflogistic_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            else
                call censored_halflogistic_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            end if
        case (14)
            if (negative) then
                call censored_gumbel_r_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            else
                call censored_gumbel_r_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            end if
        case (15)
            if (negative) then
                call censored_gumbel_l_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            else
                call censored_gumbel_l_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            end if
        case (16)
            if (negative) then
                call censored_levy_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            else
                call censored_levy_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            end if
        case (17)
            if (negative) then
                call censored_levy_l_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            else
                call censored_levy_l_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            end if
        case (18)
            if (negative) then
                call censored_landau_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            else
                call censored_landau_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            end if
        case (19)
            if (negative) then
                call censored_uniform_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            else
                call censored_uniform_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            end if
        case (20)
            if (negative) then
                call censored_arcsine_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            else
                call censored_arcsine_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            end if
        case (21)
            if (negative) then
                call censored_cosine_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            else
                call censored_cosine_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            end if
        case (22)
            if (negative) then
                call censored_anglit_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            else
                call censored_anglit_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            end if
        case (23)
            if (negative) then
                call censored_semicircular_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            else
                call censored_semicircular_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            end if
        case (24)
            if (negative) then
                call censored_maxwell_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            else
                call censored_maxwell_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            end if
        case (25)
            if (negative) then
                call censored_moyal_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            else
                call censored_moyal_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            end if
        case (26)
            if (negative) then
                call censored_hypsecant_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            else
                call censored_hypsecant_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            end if
        case (27)
            if (negative) then
                call censored_gibrat_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            else
                call censored_gibrat_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            end if
        case (28)
            if (negative) then
                call censored_wald_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            else
                call censored_wald_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            end if
        case (29)
            if (negative) then
                call censored_kstwobign_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            else
                call censored_kstwobign_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), value, status)
            end if
        case (30)
            if (negative) then
                call censored_erlang_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_erlang_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (31)
            if (negative) then
                call censored_invgamma_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_invgamma_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (32)
            if (negative) then
                call censored_invgauss_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_invgauss_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (33)
            if (negative) then
                call censored_recipinvgauss_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_recipinvgauss_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (34)
            if (negative) then
                call censored_dgamma_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_dgamma_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (35)
            if (negative) then
                call censored_dweibull_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_dweibull_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (36)
            if (negative) then
                call censored_loggamma_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_loggamma_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (37)
            if (negative) then
                call censored_gennorm_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_gennorm_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (38)
            if (negative) then
                call censored_halfgennorm_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_halfgennorm_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (39)
            if (negative) then
                call censored_laplace_asymmetric_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_laplace_asymmetric_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (40)
            if (negative) then
                call censored_genlogistic_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_genlogistic_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (41)
            if (negative) then
                call censored_gompertz_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_gompertz_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (42)
            if (negative) then
                call censored_invweibull_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_invweibull_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (43)
            if (negative) then
                call censored_weibull_max_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_weibull_max_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (44)
            if (negative) then
                call censored_fatiguelife_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_fatiguelife_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (45)
            if (negative) then
                call censored_powerlaw_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_powerlaw_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (46)
            if (negative) then
                call censored_fisk_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_fisk_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (47)
            if (negative) then
                call censored_lomax_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_lomax_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (48)
            if (negative) then
                call censored_pareto_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_pareto_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (49)
            if (negative) then
                call censored_loglaplace_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_loglaplace_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (50)
            if (negative) then
                call censored_kappa3_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_kappa3_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (51)
            if (negative) then
                call censored_exponpow_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_exponpow_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (52)
            if (negative) then
                call censored_powernorm_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_powernorm_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (53)
            if (negative) then
                call censored_genhalflogistic_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_genhalflogistic_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (54)
            if (negative) then
                call censored_truncexpon_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_truncexpon_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (55)
            if (negative) then
                call censored_bradford_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_bradford_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (56)
            if (negative) then
                call censored_t_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_t_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (57)
            if (negative) then
                call censored_chi2_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_chi2_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (58)
            if (negative) then
                call censored_chi_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_chi_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (59)
            if (negative) then
                call censored_nakagami_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_nakagami_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (60)
            if (negative) then
                call censored_rdist_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_rdist_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (61)
            if (negative) then
                call censored_skewnorm_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_skewnorm_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (62)
            if (negative) then
                call censored_pearson3_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_pearson3_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (63)
            if (negative) then
                call censored_genextreme_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_genextreme_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (64)
            if (negative) then
                call censored_genpareto_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_genpareto_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (65)
            if (negative) then
                call censored_skewcauchy_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_skewcauchy_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (66)
            if (negative) then
                call censored_foldnorm_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_foldnorm_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (67)
            if (negative) then
                call censored_foldcauchy_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_foldcauchy_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (68)
            if (negative) then
                call censored_tukeylambda_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_tukeylambda_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (69)
            if (negative) then
                call censored_kstwo_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_kstwo_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (70)
            if (negative) then
                call censored_ksone_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_ksone_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (71)
            if (negative) then
                call censored_irwinhall_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_irwinhall_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (72)
            if (negative) then
                call censored_triang_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_triang_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (73)
            if (negative) then
                call censored_vonmises_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_vonmises_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (74)
            if (negative) then
                call censored_vonmises_line_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_vonmises_line_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (75)
            if (negative) then
                call censored_wrapcauchy_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_wrapcauchy_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (76)
            if (negative) then
                call censored_rice_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_rice_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (77)
            if (negative) then
                call censored_exponnorm_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_exponnorm_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (78)
            if (negative) then
                call censored_rel_breitwigner_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_rel_breitwigner_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (79)
            if (negative) then
                call censored_argus_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_argus_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (80)
            if (negative) then
                call censored_alpha_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call censored_alpha_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case (81)
            if (negative) then
                call censored_levy_stable_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call censored_levy_stable_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case (82)
            if (negative) then
                call censored_studentized_range_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call censored_studentized_range_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case (83)
            if (negative) then
                call censored_nct_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call censored_nct_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case (84)
            if (negative) then
                call censored_geninvgauss_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call censored_geninvgauss_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case (85)
            if (negative) then
                call censored_norminvgauss_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call censored_norminvgauss_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case (86)
            if (negative) then
                call censored_genhyperbolic_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), parameters(5), value, status)
            else
                call censored_genhyperbolic_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), parameters(5), value, status)
            end if
        case (87)
            if (negative) then
                call censored_ncx2_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call censored_ncx2_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case (88)
            if (negative) then
                call censored_ncf_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), parameters(5), value, status)
            else
                call censored_ncf_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), parameters(5), value, status)
            end if
        case (89)
            if (negative) then
                call censored_dpareto_lognorm_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), parameters(5), parameters(6), value, status)
            else
                call censored_dpareto_lognorm_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), parameters(5), parameters(6), value, status)
            end if
        case (90)
            if (negative) then
                call censored_gausshyper_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), parameters(5), parameters(6), value, status)
            else
                call censored_gausshyper_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), parameters(5), parameters(6), value, status)
            end if
        case (91)
            if (negative) then
                call censored_kappa4_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call censored_kappa4_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case (92)
            if (negative) then
                call censored_crystalball_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call censored_crystalball_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case (93)
            if (negative) then
                call censored_gengamma_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call censored_gengamma_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case (94)
            if (negative) then
                call censored_truncnorm_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call censored_truncnorm_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case (95)
            if (negative) then
                call censored_truncweibull_min_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), parameters(5), value, status)
            else
                call censored_truncweibull_min_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), parameters(5), value, status)
            end if
        case (96)
            if (negative) then
                call censored_f_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call censored_f_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case (97)
            if (negative) then
                call censored_jf_skew_t_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call censored_jf_skew_t_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case (98)
            if (negative) then
                call censored_loguniform_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call censored_loguniform_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case (99)
            if (negative) then
                call censored_truncpareto_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call censored_truncpareto_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case (100)
            if (negative) then
                call censored_johnsonsb_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call censored_johnsonsb_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case (101)
            if (negative) then
                call censored_johnsonsu_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call censored_johnsonsu_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case (102)
            if (negative) then
                call censored_genexpon_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), parameters(5), value, status)
            else
                call censored_genexpon_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), parameters(5), value, status)
            end if
        case (103)
            if (negative) then
                call censored_exponweib_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call censored_exponweib_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case (104)
            if (negative) then
                call censored_mielke_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call censored_mielke_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case (105)
            if (negative) then
                call censored_powerlognorm_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call censored_powerlognorm_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case (106)
            if (negative) then
                call censored_betaprime_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call censored_betaprime_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case (107)
            if (negative) then
                call censored_trapezoid_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call censored_trapezoid_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case (108)
            if (negative) then
                call censored_burr_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call censored_burr_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case (109)
            if (negative) then
                call censored_burr12_nnlf(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call censored_burr12_loglikelihood(u, l, r, a, b, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        end select
    end subroutine evaluate_slice

    subroutine prepare_plan(nobs, dims, axis, keepdims, nout, out_shape, rank_out, status, plan)
        !! r=size(dims) in [1,15]; nobs>=0; nout is the exact retained product or one.
        !! Nonnegative dims have product nobs; out_shape has r entries. Empty extents are valid.
        integer, intent(in) :: nobs !! number of packed observations, nonnegative
        integer, intent(in) :: dims(:) !! shape (r); original extents
        integer, intent(in) :: axis !! zero for all elements, otherwise in [1,r]
        integer, intent(in) :: keepdims !! zero drops dimensions; one retains singleton extents
        integer, intent(in) :: nout !! exact output count, nonnegative
        integer, intent(out) :: out_shape(:) !! shape (r); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output shape prefix length
        integer, intent(out) :: status !! 0 success; 1 invalid shape/product/count; 2 invalid option
        type(reduction_plan), intent(out) :: plan !! validated indexing metadata, usable only on success
        integer :: rank_in, n_total, n_out, r_out, retained_rank, d
        integer :: shape_work(15), retained(15)
        logical :: ok

        status = 1
        rank_in = size(dims)
        if (rank_in < 1 .or. rank_in > 15) return
        if (size(out_shape) /= rank_in) return
        call extent_product(dims, n_total, ok)
        if (.not. ok) return
        if (n_total /= nobs) return
        status = 2
        if (axis < 0 .or. axis > rank_in) return
        if (keepdims /= 0 .and. keepdims /= 1) return

        ! Construct only validated extents; do not form overflowing products or strides.
        shape_work = 0
        retained_rank = 0
        if (axis == 0) then
            r_out = 0
            if (keepdims == 1) then
                r_out = rank_in
                shape_work(:r_out) = 1
            end if
            n_out = 1
        else
            do d = 1, rank_in
                if (d == axis) cycle
                retained_rank = retained_rank + 1
                retained(retained_rank) = dims(d)
            end do
            call extent_product(retained(:retained_rank), n_out, ok)
            status = 1
            if (.not. ok) return
            if (keepdims == 1) then
                r_out = rank_in
                shape_work(:r_out) = dims
                shape_work(axis) = 1
            else
                r_out = retained_rank
                shape_work(:r_out) = retained(:r_out)
            end if
        end if
        status = 1
        if (nout /= n_out) return

        out_shape = shape_work(:rank_in)
        rank_out = r_out
        status = 0
        plan%rank = rank_in
        plan%axis = axis
        plan%n_total = n_total
        plan%n_out = n_out
        plan%n_reduce = 0
        plan%dims(:rank_in) = dims
        if (n_out == 0 .or. n_total == 0 .or. axis == 0) return
        plan%n_reduce = dims(axis)
        plan%strides(1) = 1
        do d = 2, rank_in
            plan%strides(d) = plan%strides(d-1) * dims(d-1)
        end do
    end subroutine prepare_plan

    subroutine slice_indices(plan, output_index, indices)
        !! Only positive-size, one-axis plans from prepare_plan are accepted by callers.
        !! q=plan%n_reduce>=1, with plan%n_total>=1 and output_index in [0,plan%n_out-1].
        type(reduction_plan), intent(in) :: plan !! validated rank, extents, axis and strides
        integer, intent(in) :: output_index !! zero-based retained-element index
        integer, intent(out) :: indices(:) !! shape (q); one-based packed slice indices
        integer :: linear, base_index, d, coordinate, j

        linear = output_index
        base_index = 1
        do d = 1, plan%rank
            if (d == plan%axis) cycle
            coordinate = mod(linear, plan%dims(d))
            linear = linear / plan%dims(d)
            base_index = base_index + coordinate * plan%strides(d)
        end do
        do j = 0, plan%n_reduce-1
            indices(j+1) = base_index + j * plan%strides(plan%axis)
        end do
    end subroutine slice_indices

    pure subroutine extent_product(extents, count, ok)
        !! Multiply d=size(extents) in [0,15] nonnegative extents with overflow checks.
        !! An empty extent vector denotes a scalar (count=1); any zero gives count=0.
        integer, intent(in) :: extents(:) !! shape (d); nonnegative dimension candidates
        integer, intent(out) :: count !! product when ok is true; undefined otherwise
        logical, intent(out) :: ok !! false for negative extents or integer overflow
        integer :: j

        ok = .false.
        if (any(extents < 0)) return
        count = 0
        if (any(extents == 0)) then
            ok = .true.
            return
        end if
        count = 1
        do j = 1, size(extents)
            if (extents(j) > huge(count) / count) return
            count = count * extents(j)
        end do
        ok = .true.
    end subroutine extent_product

end module scifort_censored_nd_bridge
