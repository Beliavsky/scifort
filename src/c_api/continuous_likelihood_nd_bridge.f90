! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_continuous_likelihood_nd_bridge
    !! Descriptor-free shape adapters over the existing continuous likelihood bridge.
    !! Numerical kernels, family parameterizations and signed empty zeros are retained.
    use scifort_kinds, only : dp
    use scifort_continuous_likelihood_bridge, only : likelihood_normal_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_normal_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_exponential_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_exponential_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_logistic_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_logistic_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_laplace_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_laplace_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_cauchy_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_cauchy_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_rayleigh_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_rayleigh_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_halfnorm_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_halfnorm_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_halfcauchy_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_halfcauchy_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_halflogistic_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_halflogistic_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_gumbel_r_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_gumbel_r_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_gumbel_l_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_gumbel_l_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_uniform_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_uniform_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_weibull_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_weibull_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_lognormal_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_lognormal_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_gamma_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_gamma_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_beta_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_beta_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_invgamma_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_invgamma_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_betaprime_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_betaprime_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_burr_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_burr_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_burr12_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_burr12_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_chi2_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_chi2_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_t_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_t_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_pareto_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_pareto_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_f_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_f_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_powerlaw_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_powerlaw_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_triang_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_triang_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_genpareto_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_genpareto_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_arcsine_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_arcsine_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_lomax_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_lomax_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_chi_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_chi_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_maxwell_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_maxwell_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_cosine_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_cosine_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_semicircular_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_semicircular_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_anglit_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_anglit_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_moyal_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_moyal_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_hypsecant_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_hypsecant_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_invgauss_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_invgauss_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_levy_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_levy_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_loglaplace_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_loglaplace_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_bradford_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_bradford_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_truncexpon_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_truncexpon_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_fisk_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_fisk_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_dweibull_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_dweibull_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_alpha_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_alpha_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_fatiguelife_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_fatiguelife_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_genlogistic_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_genlogistic_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_gennorm_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_gennorm_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_nakagami_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_nakagami_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_powernorm_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_powernorm_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_loggamma_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_loggamma_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_wald_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_wald_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_gompertz_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_gompertz_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_invweibull_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_invweibull_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_genhalflogistic_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_genhalflogistic_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_exponpow_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_exponpow_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_exponweib_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_exponweib_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_powerlognorm_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_powerlognorm_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_levy_l_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_levy_l_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_weibull_max_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_weibull_max_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_rdist_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_rdist_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_skewcauchy_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_skewcauchy_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_dgamma_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_dgamma_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_laplace_asymmetric_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_laplace_asymmetric_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_truncnorm_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_truncnorm_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_loguniform_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_loguniform_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_foldnorm_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_foldnorm_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_foldcauchy_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_foldcauchy_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_recipinvgauss_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_recipinvgauss_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_truncpareto_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_truncpareto_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_exponnorm_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_exponnorm_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_johnsonsb_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_johnsonsb_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_johnsonsu_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_johnsonsu_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_trapezoid_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_trapezoid_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_mielke_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_mielke_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_gibrat_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_gibrat_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_wrapcauchy_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_wrapcauchy_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_genextreme_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_genextreme_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_kappa3_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_kappa3_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_kappa4_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_kappa4_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_truncweibull_min_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_truncweibull_min_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_gengamma_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_gengamma_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_halfgennorm_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_halfgennorm_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_argus_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_argus_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_erlang_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_erlang_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_crystalball_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_crystalball_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_jf_skew_t_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_jf_skew_t_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_pearson3_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_pearson3_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_rel_breitwigner_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_rel_breitwigner_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_genexpon_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_genexpon_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_skewnorm_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_skewnorm_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_tukeylambda_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_tukeylambda_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_rice_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_rice_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_dpareto_lognorm_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_dpareto_lognorm_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_vonmises_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_vonmises_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_vonmises_line_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_vonmises_line_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_kstwobign_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_kstwobign_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_irwinhall_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_irwinhall_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_ksone_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_ksone_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_kstwo_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_kstwo_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_levy_stable_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_levy_stable_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_studentized_range_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_studentized_range_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_ncx2_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_ncx2_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_ncf_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_ncf_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_geninvgauss_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_geninvgauss_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_norminvgauss_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_norminvgauss_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_genhyperbolic_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_genhyperbolic_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_nct_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_nct_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_gausshyper_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_gausshyper_nnlf
    use scifort_continuous_likelihood_bridge, only : likelihood_landau_loglikelihood
    use scifort_continuous_likelihood_bridge, only : likelihood_landau_nnlf
    implicit none
    private
    public :: likelihood_nd_normal_loglikelihood
    public :: likelihood_nd_normal_nnlf
    public :: likelihood_nd_exponential_loglikelihood
    public :: likelihood_nd_exponential_nnlf
    public :: likelihood_nd_logistic_loglikelihood
    public :: likelihood_nd_logistic_nnlf
    public :: likelihood_nd_laplace_loglikelihood
    public :: likelihood_nd_laplace_nnlf
    public :: likelihood_nd_cauchy_loglikelihood
    public :: likelihood_nd_cauchy_nnlf
    public :: likelihood_nd_rayleigh_loglikelihood
    public :: likelihood_nd_rayleigh_nnlf
    public :: likelihood_nd_halfnorm_loglikelihood
    public :: likelihood_nd_halfnorm_nnlf
    public :: likelihood_nd_halfcauchy_loglikelihood
    public :: likelihood_nd_halfcauchy_nnlf
    public :: likelihood_nd_halflogistic_loglikelihood
    public :: likelihood_nd_halflogistic_nnlf
    public :: likelihood_nd_gumbel_r_loglikelihood
    public :: likelihood_nd_gumbel_r_nnlf
    public :: likelihood_nd_gumbel_l_loglikelihood
    public :: likelihood_nd_gumbel_l_nnlf
    public :: likelihood_nd_uniform_loglikelihood
    public :: likelihood_nd_uniform_nnlf
    public :: likelihood_nd_weibull_loglikelihood
    public :: likelihood_nd_weibull_nnlf
    public :: likelihood_nd_lognormal_loglikelihood
    public :: likelihood_nd_lognormal_nnlf
    public :: likelihood_nd_gamma_loglikelihood
    public :: likelihood_nd_gamma_nnlf
    public :: likelihood_nd_beta_loglikelihood
    public :: likelihood_nd_beta_nnlf
    public :: likelihood_nd_invgamma_loglikelihood
    public :: likelihood_nd_invgamma_nnlf
    public :: likelihood_nd_betaprime_loglikelihood
    public :: likelihood_nd_betaprime_nnlf
    public :: likelihood_nd_burr_loglikelihood
    public :: likelihood_nd_burr_nnlf
    public :: likelihood_nd_burr12_loglikelihood
    public :: likelihood_nd_burr12_nnlf
    public :: likelihood_nd_chi2_loglikelihood
    public :: likelihood_nd_chi2_nnlf
    public :: likelihood_nd_t_loglikelihood
    public :: likelihood_nd_t_nnlf
    public :: likelihood_nd_pareto_loglikelihood
    public :: likelihood_nd_pareto_nnlf
    public :: likelihood_nd_f_loglikelihood
    public :: likelihood_nd_f_nnlf
    public :: likelihood_nd_powerlaw_loglikelihood
    public :: likelihood_nd_powerlaw_nnlf
    public :: likelihood_nd_triang_loglikelihood
    public :: likelihood_nd_triang_nnlf
    public :: likelihood_nd_genpareto_loglikelihood
    public :: likelihood_nd_genpareto_nnlf
    public :: likelihood_nd_arcsine_loglikelihood
    public :: likelihood_nd_arcsine_nnlf
    public :: likelihood_nd_lomax_loglikelihood
    public :: likelihood_nd_lomax_nnlf
    public :: likelihood_nd_chi_loglikelihood
    public :: likelihood_nd_chi_nnlf
    public :: likelihood_nd_maxwell_loglikelihood
    public :: likelihood_nd_maxwell_nnlf
    public :: likelihood_nd_cosine_loglikelihood
    public :: likelihood_nd_cosine_nnlf
    public :: likelihood_nd_semicircular_loglikelihood
    public :: likelihood_nd_semicircular_nnlf
    public :: likelihood_nd_anglit_loglikelihood
    public :: likelihood_nd_anglit_nnlf
    public :: likelihood_nd_moyal_loglikelihood
    public :: likelihood_nd_moyal_nnlf
    public :: likelihood_nd_hypsecant_loglikelihood
    public :: likelihood_nd_hypsecant_nnlf
    public :: likelihood_nd_invgauss_loglikelihood
    public :: likelihood_nd_invgauss_nnlf
    public :: likelihood_nd_levy_loglikelihood
    public :: likelihood_nd_levy_nnlf
    public :: likelihood_nd_loglaplace_loglikelihood
    public :: likelihood_nd_loglaplace_nnlf
    public :: likelihood_nd_bradford_loglikelihood
    public :: likelihood_nd_bradford_nnlf
    public :: likelihood_nd_truncexpon_loglikelihood
    public :: likelihood_nd_truncexpon_nnlf
    public :: likelihood_nd_fisk_loglikelihood
    public :: likelihood_nd_fisk_nnlf
    public :: likelihood_nd_dweibull_loglikelihood
    public :: likelihood_nd_dweibull_nnlf
    public :: likelihood_nd_alpha_loglikelihood
    public :: likelihood_nd_alpha_nnlf
    public :: likelihood_nd_fatiguelife_loglikelihood
    public :: likelihood_nd_fatiguelife_nnlf
    public :: likelihood_nd_genlogistic_loglikelihood
    public :: likelihood_nd_genlogistic_nnlf
    public :: likelihood_nd_gennorm_loglikelihood
    public :: likelihood_nd_gennorm_nnlf
    public :: likelihood_nd_nakagami_loglikelihood
    public :: likelihood_nd_nakagami_nnlf
    public :: likelihood_nd_powernorm_loglikelihood
    public :: likelihood_nd_powernorm_nnlf
    public :: likelihood_nd_loggamma_loglikelihood
    public :: likelihood_nd_loggamma_nnlf
    public :: likelihood_nd_wald_loglikelihood
    public :: likelihood_nd_wald_nnlf
    public :: likelihood_nd_gompertz_loglikelihood
    public :: likelihood_nd_gompertz_nnlf
    public :: likelihood_nd_invweibull_loglikelihood
    public :: likelihood_nd_invweibull_nnlf
    public :: likelihood_nd_genhalflogistic_loglikelihood
    public :: likelihood_nd_genhalflogistic_nnlf
    public :: likelihood_nd_exponpow_loglikelihood
    public :: likelihood_nd_exponpow_nnlf
    public :: likelihood_nd_exponweib_loglikelihood
    public :: likelihood_nd_exponweib_nnlf
    public :: likelihood_nd_powerlognorm_loglikelihood
    public :: likelihood_nd_powerlognorm_nnlf
    public :: likelihood_nd_levy_l_loglikelihood
    public :: likelihood_nd_levy_l_nnlf
    public :: likelihood_nd_weibull_max_loglikelihood
    public :: likelihood_nd_weibull_max_nnlf
    public :: likelihood_nd_rdist_loglikelihood
    public :: likelihood_nd_rdist_nnlf
    public :: likelihood_nd_skewcauchy_loglikelihood
    public :: likelihood_nd_skewcauchy_nnlf
    public :: likelihood_nd_dgamma_loglikelihood
    public :: likelihood_nd_dgamma_nnlf
    public :: likelihood_nd_laplace_asymmetric_loglikelihood
    public :: likelihood_nd_laplace_asymmetric_nnlf
    public :: likelihood_nd_truncnorm_loglikelihood
    public :: likelihood_nd_truncnorm_nnlf
    public :: likelihood_nd_loguniform_loglikelihood
    public :: likelihood_nd_loguniform_nnlf
    public :: likelihood_nd_foldnorm_loglikelihood
    public :: likelihood_nd_foldnorm_nnlf
    public :: likelihood_nd_foldcauchy_loglikelihood
    public :: likelihood_nd_foldcauchy_nnlf
    public :: likelihood_nd_recipinvgauss_loglikelihood
    public :: likelihood_nd_recipinvgauss_nnlf
    public :: likelihood_nd_truncpareto_loglikelihood
    public :: likelihood_nd_truncpareto_nnlf
    public :: likelihood_nd_exponnorm_loglikelihood
    public :: likelihood_nd_exponnorm_nnlf
    public :: likelihood_nd_johnsonsb_loglikelihood
    public :: likelihood_nd_johnsonsb_nnlf
    public :: likelihood_nd_johnsonsu_loglikelihood
    public :: likelihood_nd_johnsonsu_nnlf
    public :: likelihood_nd_trapezoid_loglikelihood
    public :: likelihood_nd_trapezoid_nnlf
    public :: likelihood_nd_mielke_loglikelihood
    public :: likelihood_nd_mielke_nnlf
    public :: likelihood_nd_gibrat_loglikelihood
    public :: likelihood_nd_gibrat_nnlf
    public :: likelihood_nd_wrapcauchy_loglikelihood
    public :: likelihood_nd_wrapcauchy_nnlf
    public :: likelihood_nd_genextreme_loglikelihood
    public :: likelihood_nd_genextreme_nnlf
    public :: likelihood_nd_kappa3_loglikelihood
    public :: likelihood_nd_kappa3_nnlf
    public :: likelihood_nd_kappa4_loglikelihood
    public :: likelihood_nd_kappa4_nnlf
    public :: likelihood_nd_truncweibull_min_loglikelihood
    public :: likelihood_nd_truncweibull_min_nnlf
    public :: likelihood_nd_gengamma_loglikelihood
    public :: likelihood_nd_gengamma_nnlf
    public :: likelihood_nd_halfgennorm_loglikelihood
    public :: likelihood_nd_halfgennorm_nnlf
    public :: likelihood_nd_argus_loglikelihood
    public :: likelihood_nd_argus_nnlf
    public :: likelihood_nd_erlang_loglikelihood
    public :: likelihood_nd_erlang_nnlf
    public :: likelihood_nd_crystalball_loglikelihood
    public :: likelihood_nd_crystalball_nnlf
    public :: likelihood_nd_jf_skew_t_loglikelihood
    public :: likelihood_nd_jf_skew_t_nnlf
    public :: likelihood_nd_pearson3_loglikelihood
    public :: likelihood_nd_pearson3_nnlf
    public :: likelihood_nd_rel_breitwigner_loglikelihood
    public :: likelihood_nd_rel_breitwigner_nnlf
    public :: likelihood_nd_genexpon_loglikelihood
    public :: likelihood_nd_genexpon_nnlf
    public :: likelihood_nd_skewnorm_loglikelihood
    public :: likelihood_nd_skewnorm_nnlf
    public :: likelihood_nd_tukeylambda_loglikelihood
    public :: likelihood_nd_tukeylambda_nnlf
    public :: likelihood_nd_rice_loglikelihood
    public :: likelihood_nd_rice_nnlf
    public :: likelihood_nd_dpareto_lognorm_loglikelihood
    public :: likelihood_nd_dpareto_lognorm_nnlf
    public :: likelihood_nd_vonmises_loglikelihood
    public :: likelihood_nd_vonmises_nnlf
    public :: likelihood_nd_vonmises_line_loglikelihood
    public :: likelihood_nd_vonmises_line_nnlf
    public :: likelihood_nd_kstwobign_loglikelihood
    public :: likelihood_nd_kstwobign_nnlf
    public :: likelihood_nd_irwinhall_loglikelihood
    public :: likelihood_nd_irwinhall_nnlf
    public :: likelihood_nd_ksone_loglikelihood
    public :: likelihood_nd_ksone_nnlf
    public :: likelihood_nd_kstwo_loglikelihood
    public :: likelihood_nd_kstwo_nnlf
    public :: likelihood_nd_levy_stable_loglikelihood
    public :: likelihood_nd_levy_stable_nnlf
    public :: likelihood_nd_studentized_range_loglikelihood
    public :: likelihood_nd_studentized_range_nnlf
    public :: likelihood_nd_ncx2_loglikelihood
    public :: likelihood_nd_ncx2_nnlf
    public :: likelihood_nd_ncf_loglikelihood
    public :: likelihood_nd_ncf_nnlf
    public :: likelihood_nd_geninvgauss_loglikelihood
    public :: likelihood_nd_geninvgauss_nnlf
    public :: likelihood_nd_norminvgauss_loglikelihood
    public :: likelihood_nd_norminvgauss_nnlf
    public :: likelihood_nd_genhyperbolic_loglikelihood
    public :: likelihood_nd_genhyperbolic_nnlf
    public :: likelihood_nd_nct_loglikelihood
    public :: likelihood_nd_nct_nnlf
    public :: likelihood_nd_gausshyper_loglikelihood
    public :: likelihood_nd_gausshyper_nnlf
    public :: likelihood_nd_landau_loglikelihood
    public :: likelihood_nd_landau_nnlf
    integer, parameter :: parameter_counts(109) = [ &
        2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 3, 3, 3, 4, 3, 4, 4, 4, 3, 3, 3, 4, 3, &
        3, 3, 2, 3, 3, 2, 2, 2, 2, 2, 2, 3, 2, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, &
        2, 3, 3, 3, 3, 4, 4, 2, 3, 3, 3, 3, 3, 4, 4, 3, 3, 3, 4, 3, 4, 4, 4, 4, 2, &
        3, 3, 3, 4, 5, 4, 3, 3, 3, 4, 4, 3, 3, 5, 3, 3, 3, 6, 3, 3, 2, 3, 3, 3, 4, &
        4, 4, 5, 4, 4, 5, 4, 6, 2 ]
contains

    subroutine likelihood_nd_normal_loglikelihood( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 normal loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 1, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_normal_loglikelihood

    subroutine likelihood_nd_normal_nnlf( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 normal nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 1, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_normal_nnlf

    subroutine likelihood_nd_exponential_loglikelihood( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 exponential loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 2, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_exponential_loglikelihood

    subroutine likelihood_nd_exponential_nnlf( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 exponential nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 2, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_exponential_nnlf

    subroutine likelihood_nd_logistic_loglikelihood( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 logistic loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 3, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_logistic_loglikelihood

    subroutine likelihood_nd_logistic_nnlf( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 logistic nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 3, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_logistic_nnlf

    subroutine likelihood_nd_laplace_loglikelihood( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 laplace loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 4, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_laplace_loglikelihood

    subroutine likelihood_nd_laplace_nnlf( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 laplace nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 4, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_laplace_nnlf

    subroutine likelihood_nd_cauchy_loglikelihood( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 cauchy loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 5, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_cauchy_loglikelihood

    subroutine likelihood_nd_cauchy_nnlf( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 cauchy nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 5, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_cauchy_nnlf

    subroutine likelihood_nd_rayleigh_loglikelihood( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 rayleigh loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 6, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_rayleigh_loglikelihood

    subroutine likelihood_nd_rayleigh_nnlf( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 rayleigh nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 6, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_rayleigh_nnlf

    subroutine likelihood_nd_halfnorm_loglikelihood( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 halfnorm loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 7, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_halfnorm_loglikelihood

    subroutine likelihood_nd_halfnorm_nnlf( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 halfnorm nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 7, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_halfnorm_nnlf

    subroutine likelihood_nd_halfcauchy_loglikelihood( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 halfcauchy loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 8, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_halfcauchy_loglikelihood

    subroutine likelihood_nd_halfcauchy_nnlf( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 halfcauchy nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 8, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_halfcauchy_nnlf

    subroutine likelihood_nd_halflogistic_loglikelihood( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 halflogistic loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 9, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_halflogistic_loglikelihood

    subroutine likelihood_nd_halflogistic_nnlf( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 halflogistic nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 9, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_halflogistic_nnlf

    subroutine likelihood_nd_gumbel_r_loglikelihood( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 gumbel_r loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 10, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_gumbel_r_loglikelihood

    subroutine likelihood_nd_gumbel_r_nnlf( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 gumbel_r nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 10, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_gumbel_r_nnlf

    subroutine likelihood_nd_gumbel_l_loglikelihood( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 gumbel_l loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 11, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_gumbel_l_loglikelihood

    subroutine likelihood_nd_gumbel_l_nnlf( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 gumbel_l nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 11, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_gumbel_l_nnlf

    subroutine likelihood_nd_uniform_loglikelihood( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 uniform loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 12, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_uniform_loglikelihood

    subroutine likelihood_nd_uniform_nnlf( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 uniform nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 12, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_uniform_nnlf

    subroutine likelihood_nd_weibull_loglikelihood( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 weibull loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! shape parameter, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 13, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_weibull_loglikelihood

    subroutine likelihood_nd_weibull_nnlf( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 weibull nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! shape parameter, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 13, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_weibull_nnlf

    subroutine likelihood_nd_lognormal_loglikelihood( &
            flat, dims, s, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 lognormal loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: s !! log-space shape, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [s, loc, scale], 14, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_lognormal_loglikelihood

    subroutine likelihood_nd_lognormal_nnlf( &
            flat, dims, s, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 lognormal nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: s !! log-space shape, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [s, loc, scale], 14, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_lognormal_nnlf

    subroutine likelihood_nd_gamma_loglikelihood( &
            flat, dims, a, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 gamma loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! shape parameter, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, loc, scale], 15, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_gamma_loglikelihood

    subroutine likelihood_nd_gamma_nnlf( &
            flat, dims, a, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 gamma nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! shape parameter, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, loc, scale], 15, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_gamma_nnlf

    subroutine likelihood_nd_beta_loglikelihood( &
            flat, dims, a, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 beta loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! first shape parameter, > 0
        real(dp), intent(in) :: b !! second shape parameter, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, b, loc, scale], 16, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_beta_loglikelihood

    subroutine likelihood_nd_beta_nnlf( &
            flat, dims, a, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 beta nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! first shape parameter, > 0
        real(dp), intent(in) :: b !! second shape parameter, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, b, loc, scale], 16, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_beta_nnlf

    subroutine likelihood_nd_invgamma_loglikelihood( &
            flat, dims, a, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 invgamma loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive inverse-gamma shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, loc, scale], 17, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_invgamma_loglikelihood

    subroutine likelihood_nd_invgamma_nnlf( &
            flat, dims, a, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 invgamma nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive inverse-gamma shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, loc, scale], 17, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_invgamma_nnlf

    subroutine likelihood_nd_betaprime_loglikelihood( &
            flat, dims, a, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 betaprime loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive first beta-prime shape parameter
        real(dp), intent(in) :: b !! positive second beta-prime shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, b, loc, scale], 18, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_betaprime_loglikelihood

    subroutine likelihood_nd_betaprime_nnlf( &
            flat, dims, a, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 betaprime nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive first beta-prime shape parameter
        real(dp), intent(in) :: b !! positive second beta-prime shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, b, loc, scale], 18, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_betaprime_nnlf

    subroutine likelihood_nd_burr_loglikelihood( &
            flat, dims, c, d, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 burr loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive finite first Burr shape parameter
        real(dp), intent(in) :: d !! positive finite second Burr shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, d, loc, scale], 19, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_burr_loglikelihood

    subroutine likelihood_nd_burr_nnlf( &
            flat, dims, c, d, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 burr nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive finite first Burr shape parameter
        real(dp), intent(in) :: d !! positive finite second Burr shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, d, loc, scale], 19, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_burr_nnlf

    subroutine likelihood_nd_burr12_loglikelihood( &
            flat, dims, c, d, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 burr12 loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive first Burr-XII shape parameter
        real(dp), intent(in) :: d !! positive second Burr-XII shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, d, loc, scale], 20, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_burr12_loglikelihood

    subroutine likelihood_nd_burr12_nnlf( &
            flat, dims, c, d, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 burr12 nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive first Burr-XII shape parameter
        real(dp), intent(in) :: d !! positive second Burr-XII shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, d, loc, scale], 20, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_burr12_nnlf

    subroutine likelihood_nd_chi2_loglikelihood( &
            flat, dims, df, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 chi2 loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: df !! degrees of freedom, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [df, loc, scale], 21, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_chi2_loglikelihood

    subroutine likelihood_nd_chi2_nnlf( &
            flat, dims, df, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 chi2 nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: df !! degrees of freedom, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [df, loc, scale], 21, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_chi2_nnlf

    subroutine likelihood_nd_t_loglikelihood( &
            flat, dims, df, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 t loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: df !! degrees of freedom, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [df, loc, scale], 22, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_t_loglikelihood

    subroutine likelihood_nd_t_nnlf( &
            flat, dims, df, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 t nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: df !! degrees of freedom, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [df, loc, scale], 22, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_t_nnlf

    subroutine likelihood_nd_pareto_loglikelihood( &
            flat, dims, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 pareto loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: b !! shape parameter, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [b, loc, scale], 23, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_pareto_loglikelihood

    subroutine likelihood_nd_pareto_nnlf( &
            flat, dims, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 pareto nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: b !! shape parameter, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [b, loc, scale], 23, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_pareto_nnlf

    subroutine likelihood_nd_f_loglikelihood( &
            flat, dims, dfn, dfd, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 f loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: dfn !! numerator degrees of freedom, > 0
        real(dp), intent(in) :: dfd !! denominator degrees of freedom, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [dfn, dfd, loc, scale], 24, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_f_loglikelihood

    subroutine likelihood_nd_f_nnlf( &
            flat, dims, dfn, dfd, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 f nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: dfn !! numerator degrees of freedom, > 0
        real(dp), intent(in) :: dfd !! denominator degrees of freedom, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [dfn, dfd, loc, scale], 24, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_f_nnlf

    subroutine likelihood_nd_powerlaw_loglikelihood( &
            flat, dims, a, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 powerlaw loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, loc, scale], 25, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_powerlaw_loglikelihood

    subroutine likelihood_nd_powerlaw_nnlf( &
            flat, dims, a, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 powerlaw nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, loc, scale], 25, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_powerlaw_nnlf

    subroutine likelihood_nd_triang_loglikelihood( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 triang loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! standardized mode in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 26, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_triang_loglikelihood

    subroutine likelihood_nd_triang_nnlf( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 triang nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! standardized mode in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 26, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_triang_nnlf

    subroutine likelihood_nd_genpareto_loglikelihood( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 genpareto loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 27, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_genpareto_loglikelihood

    subroutine likelihood_nd_genpareto_nnlf( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 genpareto nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 27, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_genpareto_nnlf

    subroutine likelihood_nd_arcsine_loglikelihood( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 arcsine loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 28, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_arcsine_loglikelihood

    subroutine likelihood_nd_arcsine_nnlf( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 arcsine nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 28, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_arcsine_nnlf

    subroutine likelihood_nd_lomax_loglikelihood( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 lomax loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 29, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_lomax_loglikelihood

    subroutine likelihood_nd_lomax_nnlf( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 lomax nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 29, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_lomax_nnlf

    subroutine likelihood_nd_chi_loglikelihood( &
            flat, dims, df, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 chi loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: df !! degrees of freedom, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [df, loc, scale], 30, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_chi_loglikelihood

    subroutine likelihood_nd_chi_nnlf( &
            flat, dims, df, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 chi nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: df !! degrees of freedom, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [df, loc, scale], 30, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_chi_nnlf

    subroutine likelihood_nd_maxwell_loglikelihood( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 maxwell loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 31, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_maxwell_loglikelihood

    subroutine likelihood_nd_maxwell_nnlf( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 maxwell nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 31, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_maxwell_nnlf

    subroutine likelihood_nd_cosine_loglikelihood( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 cosine loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 32, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_cosine_loglikelihood

    subroutine likelihood_nd_cosine_nnlf( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 cosine nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 32, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_cosine_nnlf

    subroutine likelihood_nd_semicircular_loglikelihood( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 semicircular loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 33, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_semicircular_loglikelihood

    subroutine likelihood_nd_semicircular_nnlf( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 semicircular nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 33, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_semicircular_nnlf

    subroutine likelihood_nd_anglit_loglikelihood( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 anglit loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 34, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_anglit_loglikelihood

    subroutine likelihood_nd_anglit_nnlf( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 anglit nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 34, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_anglit_nnlf

    subroutine likelihood_nd_moyal_loglikelihood( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 moyal loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 35, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_moyal_loglikelihood

    subroutine likelihood_nd_moyal_nnlf( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 moyal nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 35, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_moyal_nnlf

    subroutine likelihood_nd_hypsecant_loglikelihood( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 hypsecant loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 36, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_hypsecant_loglikelihood

    subroutine likelihood_nd_hypsecant_nnlf( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 hypsecant nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 36, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_hypsecant_nnlf

    subroutine likelihood_nd_invgauss_loglikelihood( &
            flat, dims, mu_shape, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 invgauss loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: mu_shape !! positive inverse-Gaussian shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [mu_shape, loc, scale], 37, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_invgauss_loglikelihood

    subroutine likelihood_nd_invgauss_nnlf( &
            flat, dims, mu_shape, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 invgauss nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: mu_shape !! positive inverse-Gaussian shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [mu_shape, loc, scale], 37, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_invgauss_nnlf

    subroutine likelihood_nd_levy_loglikelihood( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 levy loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 38, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_levy_loglikelihood

    subroutine likelihood_nd_levy_nnlf( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 levy nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 38, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_levy_nnlf

    subroutine likelihood_nd_loglaplace_loglikelihood( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 loglaplace loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive log-Laplace shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 39, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_loglaplace_loglikelihood

    subroutine likelihood_nd_loglaplace_nnlf( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 loglaplace nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive log-Laplace shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 39, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_loglaplace_nnlf

    subroutine likelihood_nd_bradford_loglikelihood( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 bradford loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive Bradford shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 40, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_bradford_loglikelihood

    subroutine likelihood_nd_bradford_nnlf( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 bradford nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive Bradford shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 40, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_bradford_nnlf

    subroutine likelihood_nd_truncexpon_loglikelihood( &
            flat, dims, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 truncexpon loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: b !! positive standardized upper endpoint
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [b, loc, scale], 41, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_truncexpon_loglikelihood

    subroutine likelihood_nd_truncexpon_nnlf( &
            flat, dims, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 truncexpon nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: b !! positive standardized upper endpoint
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [b, loc, scale], 41, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_truncexpon_nnlf

    subroutine likelihood_nd_fisk_loglikelihood( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 fisk loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive Fisk shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 42, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_fisk_loglikelihood

    subroutine likelihood_nd_fisk_nnlf( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 fisk nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive Fisk shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 42, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_fisk_nnlf

    subroutine likelihood_nd_dweibull_loglikelihood( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 dweibull loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive double-Weibull shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 43, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_dweibull_loglikelihood

    subroutine likelihood_nd_dweibull_nnlf( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 dweibull nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive double-Weibull shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 43, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_dweibull_nnlf

    subroutine likelihood_nd_alpha_loglikelihood( &
            flat, dims, a, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 alpha loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive alpha shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, loc, scale], 44, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_alpha_loglikelihood

    subroutine likelihood_nd_alpha_nnlf( &
            flat, dims, a, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 alpha nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive alpha shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, loc, scale], 44, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_alpha_nnlf

    subroutine likelihood_nd_fatiguelife_loglikelihood( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 fatiguelife loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive fatigue-life shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 45, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_fatiguelife_loglikelihood

    subroutine likelihood_nd_fatiguelife_nnlf( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 fatiguelife nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive fatigue-life shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 45, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_fatiguelife_nnlf

    subroutine likelihood_nd_genlogistic_loglikelihood( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 genlogistic loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive generalized-logistic shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 46, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_genlogistic_loglikelihood

    subroutine likelihood_nd_genlogistic_nnlf( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 genlogistic nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive generalized-logistic shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 46, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_genlogistic_nnlf

    subroutine likelihood_nd_gennorm_loglikelihood( &
            flat, dims, beta, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 gennorm loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: beta !! positive generalized-normal shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [beta, loc, scale], 47, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_gennorm_loglikelihood

    subroutine likelihood_nd_gennorm_nnlf( &
            flat, dims, beta, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 gennorm nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: beta !! positive generalized-normal shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [beta, loc, scale], 47, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_gennorm_nnlf

    subroutine likelihood_nd_nakagami_loglikelihood( &
            flat, dims, nu, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 nakagami loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: nu !! positive Nakagami shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [nu, loc, scale], 48, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_nakagami_loglikelihood

    subroutine likelihood_nd_nakagami_nnlf( &
            flat, dims, nu, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 nakagami nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: nu !! positive Nakagami shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [nu, loc, scale], 48, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_nakagami_nnlf

    subroutine likelihood_nd_powernorm_loglikelihood( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 powernorm loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive power-normal shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 49, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_powernorm_loglikelihood

    subroutine likelihood_nd_powernorm_nnlf( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 powernorm nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive power-normal shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 49, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_powernorm_nnlf

    subroutine likelihood_nd_loggamma_loglikelihood( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 loggamma loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive log-gamma shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 50, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_loggamma_loglikelihood

    subroutine likelihood_nd_loggamma_nnlf( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 loggamma nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive log-gamma shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 50, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_loggamma_nnlf

    subroutine likelihood_nd_wald_loglikelihood( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 wald loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 51, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_wald_loglikelihood

    subroutine likelihood_nd_wald_nnlf( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 wald nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 51, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_wald_nnlf

    subroutine likelihood_nd_gompertz_loglikelihood( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 gompertz loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive Gompertz shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 52, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_gompertz_loglikelihood

    subroutine likelihood_nd_gompertz_nnlf( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 gompertz nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive Gompertz shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 52, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_gompertz_nnlf

    subroutine likelihood_nd_invweibull_loglikelihood( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 invweibull loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive inverse-Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 53, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_invweibull_loglikelihood

    subroutine likelihood_nd_invweibull_nnlf( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 invweibull nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive inverse-Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 53, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_invweibull_nnlf

    subroutine likelihood_nd_genhalflogistic_loglikelihood( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 genhalflogistic loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive generalized half-logistic shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 54, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_genhalflogistic_loglikelihood

    subroutine likelihood_nd_genhalflogistic_nnlf( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 genhalflogistic nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive generalized half-logistic shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 54, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_genhalflogistic_nnlf

    subroutine likelihood_nd_exponpow_loglikelihood( &
            flat, dims, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 exponpow loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: b !! positive exponential-power shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [b, loc, scale], 55, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_exponpow_loglikelihood

    subroutine likelihood_nd_exponpow_nnlf( &
            flat, dims, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 exponpow nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: b !! positive exponential-power shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [b, loc, scale], 55, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_exponpow_nnlf

    subroutine likelihood_nd_exponweib_loglikelihood( &
            flat, dims, a, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 exponweib loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive exponentiation shape parameter
        real(dp), intent(in) :: c !! positive Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, c, loc, scale], 56, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_exponweib_loglikelihood

    subroutine likelihood_nd_exponweib_nnlf( &
            flat, dims, a, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 exponweib nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive exponentiation shape parameter
        real(dp), intent(in) :: c !! positive Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, c, loc, scale], 56, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_exponweib_nnlf

    subroutine likelihood_nd_powerlognorm_loglikelihood( &
            flat, dims, c, s, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 powerlognorm loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive power shape parameter
        real(dp), intent(in) :: s !! positive lognormal shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, s, loc, scale], 57, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_powerlognorm_loglikelihood

    subroutine likelihood_nd_powerlognorm_nnlf( &
            flat, dims, c, s, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 powerlognorm nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive power shape parameter
        real(dp), intent(in) :: s !! positive lognormal shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, s, loc, scale], 57, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_powerlognorm_nnlf

    subroutine likelihood_nd_levy_l_loglikelihood( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 levy_l loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! upper support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 58, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_levy_l_loglikelihood

    subroutine likelihood_nd_levy_l_nnlf( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 levy_l nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! upper support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 58, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_levy_l_nnlf

    subroutine likelihood_nd_weibull_max_loglikelihood( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 weibull_max loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive Weibull-maximum shape parameter
        real(dp), intent(in) :: loc !! upper support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 59, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_weibull_max_loglikelihood

    subroutine likelihood_nd_weibull_max_nnlf( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 weibull_max nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive Weibull-maximum shape parameter
        real(dp), intent(in) :: loc !! upper support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 59, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_weibull_max_nnlf

    subroutine likelihood_nd_rdist_loglikelihood( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 rdist loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive R-distribution shape parameter
        real(dp), intent(in) :: loc !! center of support required at this boundary
        real(dp), intent(in) :: scale !! positive half-width required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 60, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_rdist_loglikelihood

    subroutine likelihood_nd_rdist_nnlf( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 rdist nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive R-distribution shape parameter
        real(dp), intent(in) :: loc !! center of support required at this boundary
        real(dp), intent(in) :: scale !! positive half-width required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 60, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_rdist_nnlf

    subroutine likelihood_nd_skewcauchy_loglikelihood( &
            flat, dims, a, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 skewcauchy loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! skewness parameter strictly between -1 and 1
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, loc, scale], 61, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_skewcauchy_loglikelihood

    subroutine likelihood_nd_skewcauchy_nnlf( &
            flat, dims, a, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 skewcauchy nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! skewness parameter strictly between -1 and 1
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, loc, scale], 61, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_skewcauchy_nnlf

    subroutine likelihood_nd_dgamma_loglikelihood( &
            flat, dims, a, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 dgamma loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, loc, scale], 62, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_dgamma_loglikelihood

    subroutine likelihood_nd_dgamma_nnlf( &
            flat, dims, a, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 dgamma nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, loc, scale], 62, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_dgamma_nnlf

    subroutine likelihood_nd_laplace_asymmetric_loglikelihood( &
            flat, dims, kappa, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 laplace_asymmetric loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: kappa !! positive finite asymmetry parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [kappa, loc, scale], 63, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_laplace_asymmetric_loglikelihood

    subroutine likelihood_nd_laplace_asymmetric_nnlf( &
            flat, dims, kappa, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 laplace_asymmetric nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: kappa !! positive finite asymmetry parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [kappa, loc, scale], 63, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_laplace_asymmetric_nnlf

    subroutine likelihood_nd_truncnorm_loglikelihood( &
            flat, dims, a, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 truncnorm loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! finite standardized lower truncation point
        real(dp), intent(in) :: b !! finite standardized upper truncation point greater than a
        real(dp), intent(in) :: loc !! parent-normal location required at this boundary
        real(dp), intent(in) :: scale !! parent-normal standard deviation required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, b, loc, scale], 64, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_truncnorm_loglikelihood

    subroutine likelihood_nd_truncnorm_nnlf( &
            flat, dims, a, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 truncnorm nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! finite standardized lower truncation point
        real(dp), intent(in) :: b !! finite standardized upper truncation point greater than a
        real(dp), intent(in) :: loc !! parent-normal location required at this boundary
        real(dp), intent(in) :: scale !! parent-normal standard deviation required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, b, loc, scale], 64, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_truncnorm_nnlf

    subroutine likelihood_nd_loguniform_loglikelihood( &
            flat, dims, a, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 loguniform loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive finite standardized lower endpoint
        real(dp), intent(in) :: b !! finite standardized upper endpoint greater than a
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, b, loc, scale], 65, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_loguniform_loglikelihood

    subroutine likelihood_nd_loguniform_nnlf( &
            flat, dims, a, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 loguniform nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive finite standardized lower endpoint
        real(dp), intent(in) :: b !! finite standardized upper endpoint greater than a
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, b, loc, scale], 65, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_loguniform_nnlf

    subroutine likelihood_nd_foldnorm_loglikelihood( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 foldnorm loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 66, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_foldnorm_loglikelihood

    subroutine likelihood_nd_foldnorm_nnlf( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 foldnorm nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 66, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_foldnorm_nnlf

    subroutine likelihood_nd_foldcauchy_loglikelihood( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 foldcauchy loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 67, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_foldcauchy_loglikelihood

    subroutine likelihood_nd_foldcauchy_nnlf( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 foldcauchy nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 67, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_foldcauchy_nnlf

    subroutine likelihood_nd_recipinvgauss_loglikelihood( &
            flat, dims, mu_shape, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 recipinvgauss loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: mu_shape !! positive reciprocal inverse-Gaussian shape
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [mu_shape, loc, scale], 68, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_recipinvgauss_loglikelihood

    subroutine likelihood_nd_recipinvgauss_nnlf( &
            flat, dims, mu_shape, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 recipinvgauss nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: mu_shape !! positive reciprocal inverse-Gaussian shape
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [mu_shape, loc, scale], 68, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_recipinvgauss_nnlf

    subroutine likelihood_nd_truncpareto_loglikelihood( &
            flat, dims, b, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 truncpareto loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: b !! finite nonzero Pareto exponent
        real(dp), intent(in) :: c !! standardized upper endpoint greater than one
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [b, c, loc, scale], 69, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_truncpareto_loglikelihood

    subroutine likelihood_nd_truncpareto_nnlf( &
            flat, dims, b, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 truncpareto nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: b !! finite nonzero Pareto exponent
        real(dp), intent(in) :: c !! standardized upper endpoint greater than one
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [b, c, loc, scale], 69, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_truncpareto_nnlf

    subroutine likelihood_nd_exponnorm_loglikelihood( &
            flat, dims, k, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 exponnorm loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: k !! positive exponential-to-normal scale ratio
        real(dp), intent(in) :: loc !! normal-component location required at this boundary
        real(dp), intent(in) :: scale !! normal-component scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [k, loc, scale], 70, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_exponnorm_loglikelihood

    subroutine likelihood_nd_exponnorm_nnlf( &
            flat, dims, k, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 exponnorm nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: k !! positive exponential-to-normal scale ratio
        real(dp), intent(in) :: loc !! normal-component location required at this boundary
        real(dp), intent(in) :: scale !! normal-component scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [k, loc, scale], 70, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_exponnorm_nnlf

    subroutine likelihood_nd_johnsonsb_loglikelihood( &
            flat, dims, a, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 johnsonsb loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! finite first Johnson SB shape parameter
        real(dp), intent(in) :: b !! positive second Johnson SB shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, b, loc, scale], 71, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_johnsonsb_loglikelihood

    subroutine likelihood_nd_johnsonsb_nnlf( &
            flat, dims, a, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 johnsonsb nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! finite first Johnson SB shape parameter
        real(dp), intent(in) :: b !! positive second Johnson SB shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, b, loc, scale], 71, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_johnsonsb_nnlf

    subroutine likelihood_nd_johnsonsu_loglikelihood( &
            flat, dims, a, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 johnsonsu loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! finite first Johnson SU shape parameter
        real(dp), intent(in) :: b !! positive second Johnson SU shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, b, loc, scale], 72, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_johnsonsu_loglikelihood

    subroutine likelihood_nd_johnsonsu_nnlf( &
            flat, dims, a, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 johnsonsu nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! finite first Johnson SU shape parameter
        real(dp), intent(in) :: b !! positive second Johnson SU shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, b, loc, scale], 72, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_johnsonsu_nnlf

    subroutine likelihood_nd_trapezoid_loglikelihood( &
            flat, dims, c, d, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 trapezoid loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! standardized left plateau edge in [0,1]
        real(dp), intent(in) :: d !! standardized right plateau edge in [c,1]
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, d, loc, scale], 73, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_trapezoid_loglikelihood

    subroutine likelihood_nd_trapezoid_nnlf( &
            flat, dims, c, d, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 trapezoid nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! standardized left plateau edge in [0,1]
        real(dp), intent(in) :: d !! standardized right plateau edge in [c,1]
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, d, loc, scale], 73, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_trapezoid_nnlf

    subroutine likelihood_nd_mielke_loglikelihood( &
            flat, dims, k, s, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 mielke loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: k !! positive finite beta-kappa first shape parameter
        real(dp), intent(in) :: s !! positive finite beta-kappa second shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [k, s, loc, scale], 74, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_mielke_loglikelihood

    subroutine likelihood_nd_mielke_nnlf( &
            flat, dims, k, s, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 mielke nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: k !! positive finite beta-kappa first shape parameter
        real(dp), intent(in) :: s !! positive finite beta-kappa second shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [k, s, loc, scale], 74, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_mielke_nnlf

    subroutine likelihood_nd_gibrat_loglikelihood( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 gibrat loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 75, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_gibrat_loglikelihood

    subroutine likelihood_nd_gibrat_nnlf( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 gibrat nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 75, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_gibrat_nnlf

    subroutine likelihood_nd_wrapcauchy_loglikelihood( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 wrapcauchy loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! wrapped-Cauchy concentration parameter in (0,1)
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive angular scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 76, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_wrapcauchy_loglikelihood

    subroutine likelihood_nd_wrapcauchy_nnlf( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 wrapcauchy nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! wrapped-Cauchy concentration parameter in (0,1)
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive angular scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 76, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_wrapcauchy_nnlf

    subroutine likelihood_nd_genextreme_loglikelihood( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 genextreme loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! finite generalized-extreme-value shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 77, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_genextreme_loglikelihood

    subroutine likelihood_nd_genextreme_nnlf( &
            flat, dims, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 genextreme nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! finite generalized-extreme-value shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, loc, scale], 77, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_genextreme_nnlf

    subroutine likelihood_nd_kappa3_loglikelihood( &
            flat, dims, a, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 kappa3 loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive finite kappa shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, loc, scale], 78, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_kappa3_loglikelihood

    subroutine likelihood_nd_kappa3_nnlf( &
            flat, dims, a, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 kappa3 nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive finite kappa shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, loc, scale], 78, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_kappa3_nnlf

    subroutine likelihood_nd_kappa4_loglikelihood( &
            flat, dims, h, k, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 kappa4 loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: h !! finite first kappa shape parameter
        real(dp), intent(in) :: k !! finite second kappa shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [h, k, loc, scale], 79, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_kappa4_loglikelihood

    subroutine likelihood_nd_kappa4_nnlf( &
            flat, dims, h, k, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 kappa4 nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: h !! finite first kappa shape parameter
        real(dp), intent(in) :: k !! finite second kappa shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [h, k, loc, scale], 79, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_kappa4_nnlf

    subroutine likelihood_nd_truncweibull_min_loglikelihood( &
            flat, dims, c, a, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 truncweibull_min loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive finite Weibull shape parameter
        real(dp), intent(in) :: a !! standardized lower truncation point, >= 0
        real(dp), intent(in) :: b !! standardized upper truncation point, > a
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, a, b, loc, scale], 80, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_truncweibull_min_loglikelihood

    subroutine likelihood_nd_truncweibull_min_nnlf( &
            flat, dims, c, a, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 truncweibull_min nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: c !! positive finite Weibull shape parameter
        real(dp), intent(in) :: a !! standardized lower truncation point, >= 0
        real(dp), intent(in) :: b !! standardized upper truncation point, > a
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [c, a, b, loc, scale], 80, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_truncweibull_min_nnlf

    subroutine likelihood_nd_gengamma_loglikelihood( &
            flat, dims, a, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 gengamma loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive finite gamma-shape parameter
        real(dp), intent(in) :: c !! finite nonzero power parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, c, loc, scale], 81, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_gengamma_loglikelihood

    subroutine likelihood_nd_gengamma_nnlf( &
            flat, dims, a, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 gengamma nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive finite gamma-shape parameter
        real(dp), intent(in) :: c !! finite nonzero power parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, c, loc, scale], 81, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_gengamma_nnlf

    subroutine likelihood_nd_halfgennorm_loglikelihood( &
            flat, dims, beta, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 halfgennorm loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: beta !! positive finite generalized-normal shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [beta, loc, scale], 82, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_halfgennorm_loglikelihood

    subroutine likelihood_nd_halfgennorm_nnlf( &
            flat, dims, beta, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 halfgennorm nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: beta !! positive finite generalized-normal shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [beta, loc, scale], 82, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_halfgennorm_nnlf

    subroutine likelihood_nd_argus_loglikelihood( &
            flat, dims, chi, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 argus loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: chi !! positive finite ARGUS shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! support width, > 0 required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [chi, loc, scale], 83, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_argus_loglikelihood

    subroutine likelihood_nd_argus_nnlf( &
            flat, dims, chi, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 argus nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: chi !! positive finite ARGUS shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! support width, > 0 required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [chi, loc, scale], 83, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_argus_nnlf

    subroutine likelihood_nd_erlang_loglikelihood( &
            flat, dims, a, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 erlang loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive shape; conventionally integer-valued
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, loc, scale], 84, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_erlang_loglikelihood

    subroutine likelihood_nd_erlang_nnlf( &
            flat, dims, a, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 erlang nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive shape; conventionally integer-valued
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, loc, scale], 84, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_erlang_nnlf

    subroutine likelihood_nd_crystalball_loglikelihood( &
            flat, dims, beta, m, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 crystalball loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: beta !! positive tail-transition magnitude
        real(dp), intent(in) :: m !! power-law exponent, > 1
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [beta, m, loc, scale], 85, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_crystalball_loglikelihood

    subroutine likelihood_nd_crystalball_nnlf( &
            flat, dims, beta, m, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 crystalball nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: beta !! positive tail-transition magnitude
        real(dp), intent(in) :: m !! power-law exponent, > 1
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [beta, m, loc, scale], 85, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_crystalball_nnlf

    subroutine likelihood_nd_jf_skew_t_loglikelihood( &
            flat, dims, a, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 jf_skew_t loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive left-shape parameter
        real(dp), intent(in) :: b !! positive right-shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, b, loc, scale], 86, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_jf_skew_t_loglikelihood

    subroutine likelihood_nd_jf_skew_t_nnlf( &
            flat, dims, a, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 jf_skew_t nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive left-shape parameter
        real(dp), intent(in) :: b !! positive right-shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, b, loc, scale], 86, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_jf_skew_t_nnlf

    subroutine likelihood_nd_pearson3_loglikelihood( &
            flat, dims, skew, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 pearson3 loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: skew !! finite Pearson III skewness parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [skew, loc, scale], 87, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_pearson3_loglikelihood

    subroutine likelihood_nd_pearson3_nnlf( &
            flat, dims, skew, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 pearson3 nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: skew !! finite Pearson III skewness parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [skew, loc, scale], 87, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_pearson3_nnlf

    subroutine likelihood_nd_rel_breitwigner_loglikelihood( &
            flat, dims, rho, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 rel_breitwigner loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: rho !! positive resonance-to-width ratio
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [rho, loc, scale], 88, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_rel_breitwigner_loglikelihood

    subroutine likelihood_nd_rel_breitwigner_nnlf( &
            flat, dims, rho, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 rel_breitwigner nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: rho !! positive resonance-to-width ratio
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [rho, loc, scale], 88, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_rel_breitwigner_nnlf

    subroutine likelihood_nd_genexpon_loglikelihood( &
            flat, dims, a, b, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 genexpon loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive first rate parameter
        real(dp), intent(in) :: b !! positive second rate parameter
        real(dp), intent(in) :: c !! positive decay parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, b, c, loc, scale], 89, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_genexpon_loglikelihood

    subroutine likelihood_nd_genexpon_nnlf( &
            flat, dims, a, b, c, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 genexpon nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive first rate parameter
        real(dp), intent(in) :: b !! positive second rate parameter
        real(dp), intent(in) :: c !! positive decay parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, b, c, loc, scale], 89, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_genexpon_nnlf

    subroutine likelihood_nd_skewnorm_loglikelihood( &
            flat, dims, a, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 skewnorm loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! finite skewness parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, loc, scale], 90, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_skewnorm_loglikelihood

    subroutine likelihood_nd_skewnorm_nnlf( &
            flat, dims, a, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 skewnorm nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! finite skewness parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, loc, scale], 90, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_skewnorm_nnlf

    subroutine likelihood_nd_tukeylambda_loglikelihood( &
            flat, dims, lam, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 tukeylambda loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: lam !! finite Tukey lambda shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [lam, loc, scale], 91, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_tukeylambda_loglikelihood

    subroutine likelihood_nd_tukeylambda_nnlf( &
            flat, dims, lam, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 tukeylambda nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: lam !! finite Tukey lambda shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [lam, loc, scale], 91, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_tukeylambda_nnlf

    subroutine likelihood_nd_rice_loglikelihood( &
            flat, dims, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 rice loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: b !! nonnegative finite Rice shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [b, loc, scale], 92, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_rice_loglikelihood

    subroutine likelihood_nd_rice_nnlf( &
            flat, dims, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 rice nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: b !! nonnegative finite Rice shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [b, loc, scale], 92, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_rice_nnlf

    subroutine likelihood_nd_dpareto_lognorm_loglikelihood( &
            flat, dims, u, s, a, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 dpareto_lognorm loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: u !! finite lognormal location shape parameter
        real(dp), intent(in) :: s !! positive lognormal scale shape parameter
        real(dp), intent(in) :: a !! positive upper-Pareto shape parameter
        real(dp), intent(in) :: b !! positive lower-Pareto shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive outer scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [u, s, a, b, loc, scale], 93, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_dpareto_lognorm_loglikelihood

    subroutine likelihood_nd_dpareto_lognorm_nnlf( &
            flat, dims, u, s, a, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 dpareto_lognorm nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: u !! finite lognormal location shape parameter
        real(dp), intent(in) :: s !! positive lognormal scale shape parameter
        real(dp), intent(in) :: a !! positive upper-Pareto shape parameter
        real(dp), intent(in) :: b !! positive lower-Pareto shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive outer scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [u, s, a, b, loc, scale], 93, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_dpareto_lognorm_nnlf

    subroutine likelihood_nd_vonmises_loglikelihood( &
            flat, dims, kappa, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 vonmises loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! circular location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive angular scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [kappa, loc, scale], 94, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_vonmises_loglikelihood

    subroutine likelihood_nd_vonmises_nnlf( &
            flat, dims, kappa, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 vonmises nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! circular location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive angular scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [kappa, loc, scale], 94, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_vonmises_nnlf

    subroutine likelihood_nd_vonmises_line_loglikelihood( &
            flat, dims, kappa, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 vonmises_line loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! support center required at this boundary
        real(dp), intent(in) :: scale !! positive angular scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [kappa, loc, scale], 95, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_vonmises_line_loglikelihood

    subroutine likelihood_nd_vonmises_line_nnlf( &
            flat, dims, kappa, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 vonmises_line nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! support center required at this boundary
        real(dp), intent(in) :: scale !! positive angular scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [kappa, loc, scale], 95, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_vonmises_line_nnlf

    subroutine likelihood_nd_kstwobign_loglikelihood( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 kstwobign loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 96, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_kstwobign_loglikelihood

    subroutine likelihood_nd_kstwobign_nnlf( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 kstwobign nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 96, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_kstwobign_nnlf

    subroutine likelihood_nd_irwinhall_loglikelihood( &
            flat, dims, n, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 irwinhall loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: n !! positive integer number of summed uniforms
        real(dp), intent(in) :: loc !! support location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [n, loc, scale], 97, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_irwinhall_loglikelihood

    subroutine likelihood_nd_irwinhall_nnlf( &
            flat, dims, n, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 irwinhall nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: n !! positive integer number of summed uniforms
        real(dp), intent(in) :: loc !! support location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [n, loc, scale], 97, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_irwinhall_nnlf

    subroutine likelihood_nd_ksone_loglikelihood( &
            flat, dims, n, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 ksone loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: n !! positive integer sample size
        real(dp), intent(in) :: loc !! lower support location required at this boundary
        real(dp), intent(in) :: scale !! positive support scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [n, loc, scale], 98, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_ksone_loglikelihood

    subroutine likelihood_nd_ksone_nnlf( &
            flat, dims, n, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 ksone nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: n !! positive integer sample size
        real(dp), intent(in) :: loc !! lower support location required at this boundary
        real(dp), intent(in) :: scale !! positive support scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [n, loc, scale], 98, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_ksone_nnlf

    subroutine likelihood_nd_kstwo_loglikelihood( &
            flat, dims, n, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 kstwo loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: n !! positive integer sample size
        real(dp), intent(in) :: loc !! lower support location required at this boundary
        real(dp), intent(in) :: scale !! positive support scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [n, loc, scale], 99, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_kstwo_loglikelihood

    subroutine likelihood_nd_kstwo_nnlf( &
            flat, dims, n, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 kstwo nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: n !! positive integer sample size
        real(dp), intent(in) :: loc !! lower support location required at this boundary
        real(dp), intent(in) :: scale !! positive support scale required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [n, loc, scale], 99, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_kstwo_nnlf

    subroutine likelihood_nd_levy_stable_loglikelihood( &
            flat, dims, alpha, beta, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 levy_stable loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: alpha !! stability shape parameter in (0,2]
        real(dp), intent(in) :: beta !! skewness shape parameter in [-1,1]
        real(dp), intent(in) :: loc !! S1 location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [alpha, beta, loc, scale], 100, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_levy_stable_loglikelihood

    subroutine likelihood_nd_levy_stable_nnlf( &
            flat, dims, alpha, beta, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 levy_stable nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: alpha !! stability shape parameter in (0,2]
        real(dp), intent(in) :: beta !! skewness shape parameter in [-1,1]
        real(dp), intent(in) :: loc !! S1 location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [alpha, beta, loc, scale], 100, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_levy_stable_nnlf

    subroutine likelihood_nd_studentized_range_loglikelihood( &
            flat, dims, k, df, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 studentized_range loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: k !! number-of-means shape parameter, > 1
        real(dp), intent(in) :: df !! degrees of freedom, > 0
        real(dp), intent(in) :: loc !! lower support location required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [k, df, loc, scale], 101, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_studentized_range_loglikelihood

    subroutine likelihood_nd_studentized_range_nnlf( &
            flat, dims, k, df, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 studentized_range nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: k !! number-of-means shape parameter, > 1
        real(dp), intent(in) :: df !! degrees of freedom, > 0
        real(dp), intent(in) :: loc !! lower support location required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [k, df, loc, scale], 101, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_studentized_range_nnlf

    subroutine likelihood_nd_ncx2_loglikelihood( &
            flat, dims, df, nc, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 ncx2 loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: df !! positive degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [df, nc, loc, scale], 102, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_ncx2_loglikelihood

    subroutine likelihood_nd_ncx2_nnlf( &
            flat, dims, df, nc, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 ncx2 nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: df !! positive degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [df, nc, loc, scale], 102, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_ncx2_nnlf

    subroutine likelihood_nd_ncf_loglikelihood( &
            flat, dims, dfn, dfd, nc, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 ncf loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: dfn !! positive numerator degrees of freedom
        real(dp), intent(in) :: dfd !! positive denominator degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [dfn, dfd, nc, loc, scale], 103, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_ncf_loglikelihood

    subroutine likelihood_nd_ncf_nnlf( &
            flat, dims, dfn, dfd, nc, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 ncf nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: dfn !! positive numerator degrees of freedom
        real(dp), intent(in) :: dfd !! positive denominator degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [dfn, dfd, nc, loc, scale], 103, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_ncf_nnlf

    subroutine likelihood_nd_geninvgauss_loglikelihood( &
            flat, dims, p, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 geninvgauss loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: p !! real generalized-inverse-Gaussian shape
        real(dp), intent(in) :: b !! strictly positive generalized-inverse-Gaussian shape
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [p, b, loc, scale], 104, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_geninvgauss_loglikelihood

    subroutine likelihood_nd_geninvgauss_nnlf( &
            flat, dims, p, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 geninvgauss nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: p !! real generalized-inverse-Gaussian shape
        real(dp), intent(in) :: b !! strictly positive generalized-inverse-Gaussian shape
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [p, b, loc, scale], 104, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_geninvgauss_nnlf

    subroutine likelihood_nd_norminvgauss_loglikelihood( &
            flat, dims, a, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 norminvgauss loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive normal-inverse-Gaussian tail shape
        real(dp), intent(in) :: b !! normal-inverse-Gaussian skew shape with abs(b) < a
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, b, loc, scale], 105, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_norminvgauss_loglikelihood

    subroutine likelihood_nd_norminvgauss_nnlf( &
            flat, dims, a, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 norminvgauss nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive normal-inverse-Gaussian tail shape
        real(dp), intent(in) :: b !! normal-inverse-Gaussian skew shape with abs(b) < a
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, b, loc, scale], 105, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_norminvgauss_nnlf

    subroutine likelihood_nd_genhyperbolic_loglikelihood( &
            flat, dims, p, a, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 genhyperbolic loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: p !! real generalized-hyperbolic tail shape
        real(dp), intent(in) :: a !! positive generalized-hyperbolic shape
        real(dp), intent(in) :: b !! generalized-hyperbolic skew shape
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [p, a, b, loc, scale], 106, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_genhyperbolic_loglikelihood

    subroutine likelihood_nd_genhyperbolic_nnlf( &
            flat, dims, p, a, b, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 genhyperbolic nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: p !! real generalized-hyperbolic tail shape
        real(dp), intent(in) :: a !! positive generalized-hyperbolic shape
        real(dp), intent(in) :: b !! generalized-hyperbolic skew shape
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [p, a, b, loc, scale], 106, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_genhyperbolic_nnlf

    subroutine likelihood_nd_nct_loglikelihood( &
            flat, dims, df, nc, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 nct loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: df !! positive noncentral-t degrees of freedom
        real(dp), intent(in) :: nc !! finite noncentrality parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [df, nc, loc, scale], 107, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_nct_loglikelihood

    subroutine likelihood_nd_nct_nnlf( &
            flat, dims, df, nc, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 nct nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: df !! positive noncentral-t degrees of freedom
        real(dp), intent(in) :: nc !! finite noncentrality parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [df, nc, loc, scale], 107, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_nct_nnlf

    subroutine likelihood_nd_gausshyper_loglikelihood( &
            flat, dims, a, b, c, z, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 gausshyper loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive first beta-shape parameter
        real(dp), intent(in) :: b !! positive second beta-shape parameter
        real(dp), intent(in) :: c !! finite hypergeometric tilt exponent
        real(dp), intent(in) :: z !! finite tilt parameter greater than -1
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, b, c, z, loc, scale], 108, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_gausshyper_loglikelihood

    subroutine likelihood_nd_gausshyper_nnlf( &
            flat, dims, a, b, c, z, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 gausshyper nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive first beta-shape parameter
        real(dp), intent(in) :: b !! positive second beta-shape parameter
        real(dp), intent(in) :: c !! finite hypergeometric tilt exponent
        real(dp), intent(in) :: z !! finite tilt parameter greater than -1
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [a, b, c, z, loc, scale], 108, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_gausshyper_nnlf

    subroutine likelihood_nd_landau_loglikelihood( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 landau loglikelihood reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 109, &
            .false., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_landau_loglikelihood

    subroutine likelihood_nd_landau_nnlf( &
            flat, dims, loc, scale, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: rank-1 through rank-15 landau nnlf reductions.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15 and nonnegative dims with product(dims)=nobs.
        !! nout is the exact retained product, or one for all elements; check integer overflow.
        !! out_shape has ndim entries; its tail after rank_out is zero on success.
        !! Empty slices retain native signed zero, even with invalid numerical parameters.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); results in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful result rank; zero denotes one scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option

        call reduce_likelihood(flat, dims, [loc, scale], 109, &
            .true., axis, keepdims, values, out_shape, rank_out, status)
    end subroutine likelihood_nd_landau_nnlf

    subroutine reduce_likelihood(flat, dims, parameters, family, negative, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! Select native likelihood slices using the original column-major index convention.
        !! n=size(flat)>=0, r=size(dims) in [1,15], k=size(values)>=0.
        !! out_shape needs r entries; k is the exact retained product or one for all elements.
        !! p=parameter_counts(family), family in [1,109]; p is in [2,6].
        !! Empty slices yield native signed zero; empty retained extents yield no values.
        real(dp), intent(in) :: flat(:) !! shape (n); packed observations; product(dims)=n
        integer, intent(in) :: dims(:) !! shape (r); nonnegative input extents
        real(dp), intent(in) :: parameters(:) !! shape (p); family parameters in native order
        integer, intent(in) :: axis !! 0 for all elements, otherwise in [1,r]
        integer, intent(in) :: keepdims !! 0 drops dimensions, 1 keeps them with extent one
        integer, intent(in) :: family !! reviewed family ID in [1,109]
        real(dp), intent(out) :: values(:) !! shape (k); exact-sized output buffer
        integer, intent(out) :: out_shape(:) !! shape (r); result extents followed by zeros
        integer, intent(out) :: rank_out !! number of meaningful output extents
        integer, intent(out) :: status !! 0 success; 1 invalid shape/capacity; 2 invalid option
        logical, intent(in) :: negative !! select native negative log likelihood instead of log likelihood
        integer :: n_total, n_out, r_out, rank_in, n_reduce
        integer :: shape_work(15), strides(15), retained(15)
        integer :: d, i, j, linear, base_index, coordinate, retained_rank
        logical :: ok
        real(dp), allocatable :: slice(:)
        real(dp) :: value

        status = 1
        rank_in = size(dims)
        if (rank_in < 1 .or. rank_in > 15) return
        if (size(out_shape) /= rank_in) return
        call extent_product(dims, n_total, ok)
        if (.not. ok) return
        if (n_total /= size(flat)) return
        status = 2
        if (axis < 0 .or. axis > rank_in) return
        if (keepdims /= 0 .and. keepdims /= 1) return
        if (family < 1 .or. family > size(parameter_counts)) return
        status = 1
        if (size(parameters) /= parameter_counts(family)) return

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
        if (size(values) /= n_out) return

        out_shape = shape_work(:rank_in)
        rank_out = r_out
        status = 0
        if (n_out == 0) return
        if (axis == 0 .or. n_total == 0) then
            ! All-elements and zero-length slices can call one native scalar kernel.
            call evaluate_slice(flat, parameters, family, negative, value, status)
            values = value
            return
        end if
        strides(1) = 1
        do d = 2, rank_in
            strides(d) = strides(d-1) * dims(d-1)
        end do
        n_reduce = dims(axis)
        allocate(slice(n_reduce))
        do i = 0, n_out-1
            linear = i
            base_index = 1
            do d = 1, rank_in
                if (d == axis) cycle
                coordinate = mod(linear, dims(d))
                linear = linear / dims(d)
                base_index = base_index + coordinate * strides(d)
            end do
            do j = 0, n_reduce-1
                slice(j+1) = flat(base_index + j * strides(axis))
            end do
            call evaluate_slice(slice, parameters, family, negative, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine reduce_likelihood

    subroutine evaluate_slice(sample, parameters, family, negative, value, status)
        !! Forward one slice to the existing native vector adapter, preserving order.
        !! n=size(sample)>=0; p=size(parameters)=parameter_counts(family) in [2,6].
        !! family is in [1,109]; empty slices retain native signed zero.
        real(dp), intent(in) :: sample(:) !! shape (n); observations in one slice
        real(dp), intent(in) :: parameters(:) !! shape (p); native scalar parameters in declaration order
        integer, intent(in) :: family !! reviewed family ID in [1,109]
        logical, intent(in) :: negative !! use native negative log likelihood
        real(dp), intent(out) :: value !! native result including NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 success; 1 invalid parameter count; 2 invalid family ID

        status = 2
        if (family < 1 .or. family > size(parameter_counts)) return
        status = 1
        if (size(parameters) /= parameter_counts(family)) return
        select case(family)
        case(1)
            ! normal: loc, scale
            if (negative) then
                call likelihood_normal_nnlf(sample, &
                    parameters(1), parameters(2), value, status)
            else
                call likelihood_normal_loglikelihood(sample, &
                    parameters(1), parameters(2), value, status)
            end if
        case(2)
            ! exponential: loc, scale
            if (negative) then
                call likelihood_exponential_nnlf(sample, &
                    parameters(1), parameters(2), value, status)
            else
                call likelihood_exponential_loglikelihood(sample, &
                    parameters(1), parameters(2), value, status)
            end if
        case(3)
            ! logistic: loc, scale
            if (negative) then
                call likelihood_logistic_nnlf(sample, &
                    parameters(1), parameters(2), value, status)
            else
                call likelihood_logistic_loglikelihood(sample, &
                    parameters(1), parameters(2), value, status)
            end if
        case(4)
            ! laplace: loc, scale
            if (negative) then
                call likelihood_laplace_nnlf(sample, &
                    parameters(1), parameters(2), value, status)
            else
                call likelihood_laplace_loglikelihood(sample, &
                    parameters(1), parameters(2), value, status)
            end if
        case(5)
            ! cauchy: loc, scale
            if (negative) then
                call likelihood_cauchy_nnlf(sample, &
                    parameters(1), parameters(2), value, status)
            else
                call likelihood_cauchy_loglikelihood(sample, &
                    parameters(1), parameters(2), value, status)
            end if
        case(6)
            ! rayleigh: loc, scale
            if (negative) then
                call likelihood_rayleigh_nnlf(sample, &
                    parameters(1), parameters(2), value, status)
            else
                call likelihood_rayleigh_loglikelihood(sample, &
                    parameters(1), parameters(2), value, status)
            end if
        case(7)
            ! halfnorm: loc, scale
            if (negative) then
                call likelihood_halfnorm_nnlf(sample, &
                    parameters(1), parameters(2), value, status)
            else
                call likelihood_halfnorm_loglikelihood(sample, &
                    parameters(1), parameters(2), value, status)
            end if
        case(8)
            ! halfcauchy: loc, scale
            if (negative) then
                call likelihood_halfcauchy_nnlf(sample, &
                    parameters(1), parameters(2), value, status)
            else
                call likelihood_halfcauchy_loglikelihood(sample, &
                    parameters(1), parameters(2), value, status)
            end if
        case(9)
            ! halflogistic: loc, scale
            if (negative) then
                call likelihood_halflogistic_nnlf(sample, &
                    parameters(1), parameters(2), value, status)
            else
                call likelihood_halflogistic_loglikelihood(sample, &
                    parameters(1), parameters(2), value, status)
            end if
        case(10)
            ! gumbel_r: loc, scale
            if (negative) then
                call likelihood_gumbel_r_nnlf(sample, &
                    parameters(1), parameters(2), value, status)
            else
                call likelihood_gumbel_r_loglikelihood(sample, &
                    parameters(1), parameters(2), value, status)
            end if
        case(11)
            ! gumbel_l: loc, scale
            if (negative) then
                call likelihood_gumbel_l_nnlf(sample, &
                    parameters(1), parameters(2), value, status)
            else
                call likelihood_gumbel_l_loglikelihood(sample, &
                    parameters(1), parameters(2), value, status)
            end if
        case(12)
            ! uniform: loc, scale
            if (negative) then
                call likelihood_uniform_nnlf(sample, &
                    parameters(1), parameters(2), value, status)
            else
                call likelihood_uniform_loglikelihood(sample, &
                    parameters(1), parameters(2), value, status)
            end if
        case(13)
            ! weibull: c, loc, scale
            if (negative) then
                call likelihood_weibull_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_weibull_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(14)
            ! lognormal: s, loc, scale
            if (negative) then
                call likelihood_lognormal_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_lognormal_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(15)
            ! gamma: a, loc, scale
            if (negative) then
                call likelihood_gamma_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_gamma_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(16)
            ! beta: a, b, loc, scale
            if (negative) then
                call likelihood_beta_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call likelihood_beta_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case(17)
            ! invgamma: a, loc, scale
            if (negative) then
                call likelihood_invgamma_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_invgamma_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(18)
            ! betaprime: a, b, loc, scale
            if (negative) then
                call likelihood_betaprime_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call likelihood_betaprime_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case(19)
            ! burr: c, d, loc, scale
            if (negative) then
                call likelihood_burr_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call likelihood_burr_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case(20)
            ! burr12: c, d, loc, scale
            if (negative) then
                call likelihood_burr12_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call likelihood_burr12_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case(21)
            ! chi2: df, loc, scale
            if (negative) then
                call likelihood_chi2_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_chi2_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(22)
            ! t: df, loc, scale
            if (negative) then
                call likelihood_t_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_t_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(23)
            ! pareto: b, loc, scale
            if (negative) then
                call likelihood_pareto_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_pareto_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(24)
            ! f: dfn, dfd, loc, scale
            if (negative) then
                call likelihood_f_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call likelihood_f_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case(25)
            ! powerlaw: a, loc, scale
            if (negative) then
                call likelihood_powerlaw_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_powerlaw_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(26)
            ! triang: c, loc, scale
            if (negative) then
                call likelihood_triang_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_triang_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(27)
            ! genpareto: c, loc, scale
            if (negative) then
                call likelihood_genpareto_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_genpareto_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(28)
            ! arcsine: loc, scale
            if (negative) then
                call likelihood_arcsine_nnlf(sample, &
                    parameters(1), parameters(2), value, status)
            else
                call likelihood_arcsine_loglikelihood(sample, &
                    parameters(1), parameters(2), value, status)
            end if
        case(29)
            ! lomax: c, loc, scale
            if (negative) then
                call likelihood_lomax_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_lomax_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(30)
            ! chi: df, loc, scale
            if (negative) then
                call likelihood_chi_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_chi_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(31)
            ! maxwell: loc, scale
            if (negative) then
                call likelihood_maxwell_nnlf(sample, &
                    parameters(1), parameters(2), value, status)
            else
                call likelihood_maxwell_loglikelihood(sample, &
                    parameters(1), parameters(2), value, status)
            end if
        case(32)
            ! cosine: loc, scale
            if (negative) then
                call likelihood_cosine_nnlf(sample, &
                    parameters(1), parameters(2), value, status)
            else
                call likelihood_cosine_loglikelihood(sample, &
                    parameters(1), parameters(2), value, status)
            end if
        case(33)
            ! semicircular: loc, scale
            if (negative) then
                call likelihood_semicircular_nnlf(sample, &
                    parameters(1), parameters(2), value, status)
            else
                call likelihood_semicircular_loglikelihood(sample, &
                    parameters(1), parameters(2), value, status)
            end if
        case(34)
            ! anglit: loc, scale
            if (negative) then
                call likelihood_anglit_nnlf(sample, &
                    parameters(1), parameters(2), value, status)
            else
                call likelihood_anglit_loglikelihood(sample, &
                    parameters(1), parameters(2), value, status)
            end if
        case(35)
            ! moyal: loc, scale
            if (negative) then
                call likelihood_moyal_nnlf(sample, &
                    parameters(1), parameters(2), value, status)
            else
                call likelihood_moyal_loglikelihood(sample, &
                    parameters(1), parameters(2), value, status)
            end if
        case(36)
            ! hypsecant: loc, scale
            if (negative) then
                call likelihood_hypsecant_nnlf(sample, &
                    parameters(1), parameters(2), value, status)
            else
                call likelihood_hypsecant_loglikelihood(sample, &
                    parameters(1), parameters(2), value, status)
            end if
        case(37)
            ! invgauss: mu_shape, loc, scale
            if (negative) then
                call likelihood_invgauss_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_invgauss_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(38)
            ! levy: loc, scale
            if (negative) then
                call likelihood_levy_nnlf(sample, &
                    parameters(1), parameters(2), value, status)
            else
                call likelihood_levy_loglikelihood(sample, &
                    parameters(1), parameters(2), value, status)
            end if
        case(39)
            ! loglaplace: c, loc, scale
            if (negative) then
                call likelihood_loglaplace_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_loglaplace_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(40)
            ! bradford: c, loc, scale
            if (negative) then
                call likelihood_bradford_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_bradford_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(41)
            ! truncexpon: b, loc, scale
            if (negative) then
                call likelihood_truncexpon_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_truncexpon_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(42)
            ! fisk: c, loc, scale
            if (negative) then
                call likelihood_fisk_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_fisk_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(43)
            ! dweibull: c, loc, scale
            if (negative) then
                call likelihood_dweibull_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_dweibull_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(44)
            ! alpha: a, loc, scale
            if (negative) then
                call likelihood_alpha_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_alpha_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(45)
            ! fatiguelife: c, loc, scale
            if (negative) then
                call likelihood_fatiguelife_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_fatiguelife_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(46)
            ! genlogistic: c, loc, scale
            if (negative) then
                call likelihood_genlogistic_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_genlogistic_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(47)
            ! gennorm: beta, loc, scale
            if (negative) then
                call likelihood_gennorm_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_gennorm_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(48)
            ! nakagami: nu, loc, scale
            if (negative) then
                call likelihood_nakagami_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_nakagami_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(49)
            ! powernorm: c, loc, scale
            if (negative) then
                call likelihood_powernorm_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_powernorm_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(50)
            ! loggamma: c, loc, scale
            if (negative) then
                call likelihood_loggamma_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_loggamma_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(51)
            ! wald: loc, scale
            if (negative) then
                call likelihood_wald_nnlf(sample, &
                    parameters(1), parameters(2), value, status)
            else
                call likelihood_wald_loglikelihood(sample, &
                    parameters(1), parameters(2), value, status)
            end if
        case(52)
            ! gompertz: c, loc, scale
            if (negative) then
                call likelihood_gompertz_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_gompertz_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(53)
            ! invweibull: c, loc, scale
            if (negative) then
                call likelihood_invweibull_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_invweibull_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(54)
            ! genhalflogistic: c, loc, scale
            if (negative) then
                call likelihood_genhalflogistic_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_genhalflogistic_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(55)
            ! exponpow: b, loc, scale
            if (negative) then
                call likelihood_exponpow_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_exponpow_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(56)
            ! exponweib: a, c, loc, scale
            if (negative) then
                call likelihood_exponweib_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call likelihood_exponweib_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case(57)
            ! powerlognorm: c, s, loc, scale
            if (negative) then
                call likelihood_powerlognorm_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call likelihood_powerlognorm_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case(58)
            ! levy_l: loc, scale
            if (negative) then
                call likelihood_levy_l_nnlf(sample, &
                    parameters(1), parameters(2), value, status)
            else
                call likelihood_levy_l_loglikelihood(sample, &
                    parameters(1), parameters(2), value, status)
            end if
        case(59)
            ! weibull_max: c, loc, scale
            if (negative) then
                call likelihood_weibull_max_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_weibull_max_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(60)
            ! rdist: c, loc, scale
            if (negative) then
                call likelihood_rdist_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_rdist_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(61)
            ! skewcauchy: a, loc, scale
            if (negative) then
                call likelihood_skewcauchy_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_skewcauchy_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(62)
            ! dgamma: a, loc, scale
            if (negative) then
                call likelihood_dgamma_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_dgamma_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(63)
            ! laplace_asymmetric: kappa, loc, scale
            if (negative) then
                call likelihood_laplace_asymmetric_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_laplace_asymmetric_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(64)
            ! truncnorm: a, b, loc, scale
            if (negative) then
                call likelihood_truncnorm_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call likelihood_truncnorm_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case(65)
            ! loguniform: a, b, loc, scale
            if (negative) then
                call likelihood_loguniform_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call likelihood_loguniform_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case(66)
            ! foldnorm: c, loc, scale
            if (negative) then
                call likelihood_foldnorm_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_foldnorm_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(67)
            ! foldcauchy: c, loc, scale
            if (negative) then
                call likelihood_foldcauchy_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_foldcauchy_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(68)
            ! recipinvgauss: mu_shape, loc, scale
            if (negative) then
                call likelihood_recipinvgauss_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_recipinvgauss_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(69)
            ! truncpareto: b, c, loc, scale
            if (negative) then
                call likelihood_truncpareto_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call likelihood_truncpareto_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case(70)
            ! exponnorm: k, loc, scale
            if (negative) then
                call likelihood_exponnorm_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_exponnorm_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(71)
            ! johnsonsb: a, b, loc, scale
            if (negative) then
                call likelihood_johnsonsb_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call likelihood_johnsonsb_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case(72)
            ! johnsonsu: a, b, loc, scale
            if (negative) then
                call likelihood_johnsonsu_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call likelihood_johnsonsu_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case(73)
            ! trapezoid: c, d, loc, scale
            if (negative) then
                call likelihood_trapezoid_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call likelihood_trapezoid_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case(74)
            ! mielke: k, s, loc, scale
            if (negative) then
                call likelihood_mielke_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call likelihood_mielke_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case(75)
            ! gibrat: loc, scale
            if (negative) then
                call likelihood_gibrat_nnlf(sample, &
                    parameters(1), parameters(2), value, status)
            else
                call likelihood_gibrat_loglikelihood(sample, &
                    parameters(1), parameters(2), value, status)
            end if
        case(76)
            ! wrapcauchy: c, loc, scale
            if (negative) then
                call likelihood_wrapcauchy_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_wrapcauchy_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(77)
            ! genextreme: c, loc, scale
            if (negative) then
                call likelihood_genextreme_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_genextreme_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(78)
            ! kappa3: a, loc, scale
            if (negative) then
                call likelihood_kappa3_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_kappa3_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(79)
            ! kappa4: h, k, loc, scale
            if (negative) then
                call likelihood_kappa4_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call likelihood_kappa4_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case(80)
            ! truncweibull_min: c, a, b, loc, scale
            if (negative) then
                call likelihood_truncweibull_min_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), parameters(5), value, status)
            else
                call likelihood_truncweibull_min_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), parameters(5), value, status)
            end if
        case(81)
            ! gengamma: a, c, loc, scale
            if (negative) then
                call likelihood_gengamma_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call likelihood_gengamma_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case(82)
            ! halfgennorm: beta, loc, scale
            if (negative) then
                call likelihood_halfgennorm_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_halfgennorm_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(83)
            ! argus: chi, loc, scale
            if (negative) then
                call likelihood_argus_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_argus_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(84)
            ! erlang: a, loc, scale
            if (negative) then
                call likelihood_erlang_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_erlang_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(85)
            ! crystalball: beta, m, loc, scale
            if (negative) then
                call likelihood_crystalball_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call likelihood_crystalball_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case(86)
            ! jf_skew_t: a, b, loc, scale
            if (negative) then
                call likelihood_jf_skew_t_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call likelihood_jf_skew_t_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case(87)
            ! pearson3: skew, loc, scale
            if (negative) then
                call likelihood_pearson3_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_pearson3_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(88)
            ! rel_breitwigner: rho, loc, scale
            if (negative) then
                call likelihood_rel_breitwigner_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_rel_breitwigner_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(89)
            ! genexpon: a, b, c, loc, scale
            if (negative) then
                call likelihood_genexpon_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), parameters(5), value, status)
            else
                call likelihood_genexpon_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), parameters(5), value, status)
            end if
        case(90)
            ! skewnorm: a, loc, scale
            if (negative) then
                call likelihood_skewnorm_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_skewnorm_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(91)
            ! tukeylambda: lam, loc, scale
            if (negative) then
                call likelihood_tukeylambda_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_tukeylambda_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(92)
            ! rice: b, loc, scale
            if (negative) then
                call likelihood_rice_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_rice_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(93)
            ! dpareto_lognorm: u, s, a, b, loc, scale
            if (negative) then
                call likelihood_dpareto_lognorm_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), parameters(5), parameters(6), value, status)
            else
                call likelihood_dpareto_lognorm_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), parameters(5), parameters(6), value, status)
            end if
        case(94)
            ! vonmises: kappa, loc, scale
            if (negative) then
                call likelihood_vonmises_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_vonmises_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(95)
            ! vonmises_line: kappa, loc, scale
            if (negative) then
                call likelihood_vonmises_line_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_vonmises_line_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(96)
            ! kstwobign: loc, scale
            if (negative) then
                call likelihood_kstwobign_nnlf(sample, &
                    parameters(1), parameters(2), value, status)
            else
                call likelihood_kstwobign_loglikelihood(sample, &
                    parameters(1), parameters(2), value, status)
            end if
        case(97)
            ! irwinhall: n, loc, scale
            if (negative) then
                call likelihood_irwinhall_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_irwinhall_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(98)
            ! ksone: n, loc, scale
            if (negative) then
                call likelihood_ksone_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_ksone_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(99)
            ! kstwo: n, loc, scale
            if (negative) then
                call likelihood_kstwo_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            else
                call likelihood_kstwo_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), value, status)
            end if
        case(100)
            ! levy_stable: alpha, beta, loc, scale
            if (negative) then
                call likelihood_levy_stable_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call likelihood_levy_stable_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case(101)
            ! studentized_range: k, df, loc, scale
            if (negative) then
                call likelihood_studentized_range_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call likelihood_studentized_range_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case(102)
            ! ncx2: df, nc, loc, scale
            if (negative) then
                call likelihood_ncx2_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call likelihood_ncx2_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case(103)
            ! ncf: dfn, dfd, nc, loc, scale
            if (negative) then
                call likelihood_ncf_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), parameters(5), value, status)
            else
                call likelihood_ncf_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), parameters(5), value, status)
            end if
        case(104)
            ! geninvgauss: p, b, loc, scale
            if (negative) then
                call likelihood_geninvgauss_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call likelihood_geninvgauss_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case(105)
            ! norminvgauss: a, b, loc, scale
            if (negative) then
                call likelihood_norminvgauss_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call likelihood_norminvgauss_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case(106)
            ! genhyperbolic: p, a, b, loc, scale
            if (negative) then
                call likelihood_genhyperbolic_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), parameters(5), value, status)
            else
                call likelihood_genhyperbolic_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), parameters(5), value, status)
            end if
        case(107)
            ! nct: df, nc, loc, scale
            if (negative) then
                call likelihood_nct_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            else
                call likelihood_nct_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), value, status)
            end if
        case(108)
            ! gausshyper: a, b, c, z, loc, scale
            if (negative) then
                call likelihood_gausshyper_nnlf(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), parameters(5), parameters(6), value, status)
            else
                call likelihood_gausshyper_loglikelihood(sample, &
                    parameters(1), parameters(2), parameters(3), parameters(4), parameters(5), parameters(6), value, status)
            end if
        case(109)
            ! landau: loc, scale
            if (negative) then
                call likelihood_landau_nnlf(sample, &
                    parameters(1), parameters(2), value, status)
            else
                call likelihood_landau_loglikelihood(sample, &
                    parameters(1), parameters(2), value, status)
            end if
        end select
    end subroutine evaluate_slice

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
end module scifort_continuous_likelihood_nd_bridge
