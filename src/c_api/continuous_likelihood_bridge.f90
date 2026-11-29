! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_continuous_likelihood_bridge
    !! Stateless adapters preserving ordinary continuous likelihood reductions.
    use scifort_kinds, only : dp
    use scifort_likelihood, only : &
        native_normal_loglikelihood => normal_loglikelihood, &
        native_normal_nnlf => normal_nnlf, &
        native_exponential_loglikelihood => exponential_loglikelihood, &
        native_exponential_nnlf => exponential_nnlf, &
        native_logistic_loglikelihood => logistic_loglikelihood, &
        native_logistic_nnlf => logistic_nnlf, &
        native_laplace_loglikelihood => laplace_loglikelihood, &
        native_laplace_nnlf => laplace_nnlf, &
        native_cauchy_loglikelihood => cauchy_loglikelihood, &
        native_cauchy_nnlf => cauchy_nnlf, &
        native_rayleigh_loglikelihood => rayleigh_loglikelihood, &
        native_rayleigh_nnlf => rayleigh_nnlf, &
        native_halfnorm_loglikelihood => halfnorm_loglikelihood, &
        native_halfnorm_nnlf => halfnorm_nnlf, &
        native_halfcauchy_loglikelihood => halfcauchy_loglikelihood, &
        native_halfcauchy_nnlf => halfcauchy_nnlf, &
        native_halflogistic_loglikelihood => halflogistic_loglikelihood, &
        native_halflogistic_nnlf => halflogistic_nnlf, &
        native_gumbel_r_loglikelihood => gumbel_r_loglikelihood, &
        native_gumbel_r_nnlf => gumbel_r_nnlf, &
        native_gumbel_l_loglikelihood => gumbel_l_loglikelihood, &
        native_gumbel_l_nnlf => gumbel_l_nnlf, &
        native_uniform_loglikelihood => uniform_loglikelihood, &
        native_uniform_nnlf => uniform_nnlf, &
        native_weibull_loglikelihood => weibull_loglikelihood, &
        native_weibull_nnlf => weibull_nnlf, &
        native_lognormal_loglikelihood => lognormal_loglikelihood, &
        native_lognormal_nnlf => lognormal_nnlf, &
        native_gamma_loglikelihood => gamma_loglikelihood, &
        native_gamma_nnlf => gamma_nnlf, &
        native_beta_loglikelihood => beta_loglikelihood, &
        native_beta_nnlf => beta_nnlf, &
        native_invgamma_loglikelihood => invgamma_loglikelihood, &
        native_invgamma_nnlf => invgamma_nnlf, &
        native_betaprime_loglikelihood => betaprime_loglikelihood, &
        native_betaprime_nnlf => betaprime_nnlf, &
        native_burr_loglikelihood => burr_loglikelihood, &
        native_burr_nnlf => burr_nnlf, &
        native_burr12_loglikelihood => burr12_loglikelihood, &
        native_burr12_nnlf => burr12_nnlf, &
        native_chi2_loglikelihood => chi2_loglikelihood, &
        native_chi2_nnlf => chi2_nnlf, &
        native_t_loglikelihood => t_loglikelihood, &
        native_t_nnlf => t_nnlf, &
        native_pareto_loglikelihood => pareto_loglikelihood, &
        native_pareto_nnlf => pareto_nnlf, &
        native_f_loglikelihood => f_loglikelihood, &
        native_f_nnlf => f_nnlf, &
        native_powerlaw_loglikelihood => powerlaw_loglikelihood, &
        native_powerlaw_nnlf => powerlaw_nnlf, &
        native_triang_loglikelihood => triang_loglikelihood, &
        native_triang_nnlf => triang_nnlf, &
        native_genpareto_loglikelihood => genpareto_loglikelihood, &
        native_genpareto_nnlf => genpareto_nnlf, &
        native_arcsine_loglikelihood => arcsine_loglikelihood, &
        native_arcsine_nnlf => arcsine_nnlf, &
        native_lomax_loglikelihood => lomax_loglikelihood, &
        native_lomax_nnlf => lomax_nnlf, &
        native_chi_loglikelihood => chi_loglikelihood, &
        native_chi_nnlf => chi_nnlf, &
        native_maxwell_loglikelihood => maxwell_loglikelihood, &
        native_maxwell_nnlf => maxwell_nnlf, &
        native_cosine_loglikelihood => cosine_loglikelihood, &
        native_cosine_nnlf => cosine_nnlf, &
        native_semicircular_loglikelihood => semicircular_loglikelihood, &
        native_semicircular_nnlf => semicircular_nnlf, &
        native_anglit_loglikelihood => anglit_loglikelihood, &
        native_anglit_nnlf => anglit_nnlf, &
        native_moyal_loglikelihood => moyal_loglikelihood, &
        native_moyal_nnlf => moyal_nnlf, &
        native_hypsecant_loglikelihood => hypsecant_loglikelihood, &
        native_hypsecant_nnlf => hypsecant_nnlf, &
        native_invgauss_loglikelihood => invgauss_loglikelihood, &
        native_invgauss_nnlf => invgauss_nnlf, &
        native_levy_loglikelihood => levy_loglikelihood, &
        native_levy_nnlf => levy_nnlf, &
        native_loglaplace_loglikelihood => loglaplace_loglikelihood, &
        native_loglaplace_nnlf => loglaplace_nnlf, &
        native_bradford_loglikelihood => bradford_loglikelihood, &
        native_bradford_nnlf => bradford_nnlf, &
        native_truncexpon_loglikelihood => truncexpon_loglikelihood, &
        native_truncexpon_nnlf => truncexpon_nnlf, &
        native_fisk_loglikelihood => fisk_loglikelihood, &
        native_fisk_nnlf => fisk_nnlf, &
        native_dweibull_loglikelihood => dweibull_loglikelihood, &
        native_dweibull_nnlf => dweibull_nnlf, &
        native_alpha_loglikelihood => alpha_loglikelihood, &
        native_alpha_nnlf => alpha_nnlf, &
        native_fatiguelife_loglikelihood => fatiguelife_loglikelihood, &
        native_fatiguelife_nnlf => fatiguelife_nnlf, &
        native_genlogistic_loglikelihood => genlogistic_loglikelihood, &
        native_genlogistic_nnlf => genlogistic_nnlf, &
        native_gennorm_loglikelihood => gennorm_loglikelihood, &
        native_gennorm_nnlf => gennorm_nnlf, &
        native_nakagami_loglikelihood => nakagami_loglikelihood, &
        native_nakagami_nnlf => nakagami_nnlf, &
        native_powernorm_loglikelihood => powernorm_loglikelihood, &
        native_powernorm_nnlf => powernorm_nnlf, &
        native_loggamma_loglikelihood => loggamma_loglikelihood, &
        native_loggamma_nnlf => loggamma_nnlf, &
        native_wald_loglikelihood => wald_loglikelihood, &
        native_wald_nnlf => wald_nnlf, &
        native_gompertz_loglikelihood => gompertz_loglikelihood, &
        native_gompertz_nnlf => gompertz_nnlf, &
        native_invweibull_loglikelihood => invweibull_loglikelihood, &
        native_invweibull_nnlf => invweibull_nnlf, &
        native_genhalflogistic_loglikelihood => genhalflogistic_loglikelihood, &
        native_genhalflogistic_nnlf => genhalflogistic_nnlf, &
        native_exponpow_loglikelihood => exponpow_loglikelihood, &
        native_exponpow_nnlf => exponpow_nnlf, &
        native_exponweib_loglikelihood => exponweib_loglikelihood, &
        native_exponweib_nnlf => exponweib_nnlf, &
        native_powerlognorm_loglikelihood => powerlognorm_loglikelihood, &
        native_powerlognorm_nnlf => powerlognorm_nnlf, &
        native_levy_l_loglikelihood => levy_l_loglikelihood, &
        native_levy_l_nnlf => levy_l_nnlf, &
        native_weibull_max_loglikelihood => weibull_max_loglikelihood, &
        native_weibull_max_nnlf => weibull_max_nnlf, &
        native_rdist_loglikelihood => rdist_loglikelihood, &
        native_rdist_nnlf => rdist_nnlf, &
        native_skewcauchy_loglikelihood => skewcauchy_loglikelihood, &
        native_skewcauchy_nnlf => skewcauchy_nnlf, &
        native_dgamma_loglikelihood => dgamma_loglikelihood, &
        native_dgamma_nnlf => dgamma_nnlf, &
        native_laplace_asymmetric_loglikelihood => laplace_asymmetric_loglikelihood, &
        native_laplace_asymmetric_nnlf => laplace_asymmetric_nnlf, &
        native_truncnorm_loglikelihood => truncnorm_loglikelihood, &
        native_truncnorm_nnlf => truncnorm_nnlf, &
        native_loguniform_loglikelihood => loguniform_loglikelihood, &
        native_loguniform_nnlf => loguniform_nnlf, &
        native_foldnorm_loglikelihood => foldnorm_loglikelihood, &
        native_foldnorm_nnlf => foldnorm_nnlf, &
        native_foldcauchy_loglikelihood => foldcauchy_loglikelihood, &
        native_foldcauchy_nnlf => foldcauchy_nnlf, &
        native_recipinvgauss_loglikelihood => recipinvgauss_loglikelihood, &
        native_recipinvgauss_nnlf => recipinvgauss_nnlf, &
        native_truncpareto_loglikelihood => truncpareto_loglikelihood, &
        native_truncpareto_nnlf => truncpareto_nnlf, &
        native_exponnorm_loglikelihood => exponnorm_loglikelihood, &
        native_exponnorm_nnlf => exponnorm_nnlf, &
        native_johnsonsb_loglikelihood => johnsonsb_loglikelihood, &
        native_johnsonsb_nnlf => johnsonsb_nnlf, &
        native_johnsonsu_loglikelihood => johnsonsu_loglikelihood, &
        native_johnsonsu_nnlf => johnsonsu_nnlf, &
        native_trapezoid_loglikelihood => trapezoid_loglikelihood, &
        native_trapezoid_nnlf => trapezoid_nnlf, &
        native_mielke_loglikelihood => mielke_loglikelihood, &
        native_mielke_nnlf => mielke_nnlf, &
        native_gibrat_loglikelihood => gibrat_loglikelihood, &
        native_gibrat_nnlf => gibrat_nnlf, &
        native_wrapcauchy_loglikelihood => wrapcauchy_loglikelihood, &
        native_wrapcauchy_nnlf => wrapcauchy_nnlf, &
        native_genextreme_loglikelihood => genextreme_loglikelihood, &
        native_genextreme_nnlf => genextreme_nnlf, &
        native_kappa3_loglikelihood => kappa3_loglikelihood, &
        native_kappa3_nnlf => kappa3_nnlf, &
        native_kappa4_loglikelihood => kappa4_loglikelihood, &
        native_kappa4_nnlf => kappa4_nnlf, &
        native_truncweibull_min_loglikelihood => truncweibull_min_loglikelihood, &
        native_truncweibull_min_nnlf => truncweibull_min_nnlf, &
        native_gengamma_loglikelihood => gengamma_loglikelihood, &
        native_gengamma_nnlf => gengamma_nnlf, &
        native_halfgennorm_loglikelihood => halfgennorm_loglikelihood, &
        native_halfgennorm_nnlf => halfgennorm_nnlf, &
        native_argus_loglikelihood => argus_loglikelihood, &
        native_argus_nnlf => argus_nnlf, &
        native_erlang_loglikelihood => erlang_loglikelihood, &
        native_erlang_nnlf => erlang_nnlf, &
        native_crystalball_loglikelihood => crystalball_loglikelihood, &
        native_crystalball_nnlf => crystalball_nnlf, &
        native_jf_skew_t_loglikelihood => jf_skew_t_loglikelihood, &
        native_jf_skew_t_nnlf => jf_skew_t_nnlf, &
        native_pearson3_loglikelihood => pearson3_loglikelihood, &
        native_pearson3_nnlf => pearson3_nnlf, &
        native_rel_breitwigner_loglikelihood => rel_breitwigner_loglikelihood, &
        native_rel_breitwigner_nnlf => rel_breitwigner_nnlf, &
        native_genexpon_loglikelihood => genexpon_loglikelihood, &
        native_genexpon_nnlf => genexpon_nnlf, &
        native_skewnorm_loglikelihood => skewnorm_loglikelihood, &
        native_skewnorm_nnlf => skewnorm_nnlf, &
        native_tukeylambda_loglikelihood => tukeylambda_loglikelihood, &
        native_tukeylambda_nnlf => tukeylambda_nnlf, &
        native_rice_loglikelihood => rice_loglikelihood, &
        native_rice_nnlf => rice_nnlf, &
        native_dpareto_lognorm_loglikelihood => dpareto_lognorm_loglikelihood, &
        native_dpareto_lognorm_nnlf => dpareto_lognorm_nnlf, &
        native_vonmises_loglikelihood => vonmises_loglikelihood, &
        native_vonmises_nnlf => vonmises_nnlf, &
        native_vonmises_line_loglikelihood => vonmises_line_loglikelihood, &
        native_vonmises_line_nnlf => vonmises_line_nnlf, &
        native_kstwobign_loglikelihood => kstwobign_loglikelihood, &
        native_kstwobign_nnlf => kstwobign_nnlf, &
        native_irwinhall_loglikelihood => irwinhall_loglikelihood, &
        native_irwinhall_nnlf => irwinhall_nnlf, &
        native_ksone_loglikelihood => ksone_loglikelihood, &
        native_ksone_nnlf => ksone_nnlf, &
        native_kstwo_loglikelihood => kstwo_loglikelihood, &
        native_kstwo_nnlf => kstwo_nnlf, &
        native_levy_stable_loglikelihood => levy_stable_loglikelihood, &
        native_levy_stable_nnlf => levy_stable_nnlf, &
        native_studentized_range_loglikelihood => studentized_range_loglikelihood, &
        native_studentized_range_nnlf => studentized_range_nnlf, &
        native_ncx2_loglikelihood => ncx2_loglikelihood, &
        native_ncx2_nnlf => ncx2_nnlf, &
        native_ncf_loglikelihood => ncf_loglikelihood, &
        native_ncf_nnlf => ncf_nnlf, &
        native_geninvgauss_loglikelihood => geninvgauss_loglikelihood, &
        native_geninvgauss_nnlf => geninvgauss_nnlf, &
        native_norminvgauss_loglikelihood => norminvgauss_loglikelihood, &
        native_norminvgauss_nnlf => norminvgauss_nnlf, &
        native_genhyperbolic_loglikelihood => genhyperbolic_loglikelihood, &
        native_genhyperbolic_nnlf => genhyperbolic_nnlf, &
        native_nct_loglikelihood => nct_loglikelihood, &
        native_nct_nnlf => nct_nnlf, &
        native_gausshyper_loglikelihood => gausshyper_loglikelihood, &
        native_gausshyper_nnlf => gausshyper_nnlf, &
        native_landau_loglikelihood => landau_loglikelihood, &
        native_landau_nnlf => landau_nnlf
    implicit none
    private
    public :: likelihood_normal_loglikelihood
    public :: likelihood_normal_nnlf
    public :: likelihood_exponential_loglikelihood
    public :: likelihood_exponential_nnlf
    public :: likelihood_logistic_loglikelihood
    public :: likelihood_logistic_nnlf
    public :: likelihood_laplace_loglikelihood
    public :: likelihood_laplace_nnlf
    public :: likelihood_cauchy_loglikelihood
    public :: likelihood_cauchy_nnlf
    public :: likelihood_rayleigh_loglikelihood
    public :: likelihood_rayleigh_nnlf
    public :: likelihood_halfnorm_loglikelihood
    public :: likelihood_halfnorm_nnlf
    public :: likelihood_halfcauchy_loglikelihood
    public :: likelihood_halfcauchy_nnlf
    public :: likelihood_halflogistic_loglikelihood
    public :: likelihood_halflogistic_nnlf
    public :: likelihood_gumbel_r_loglikelihood
    public :: likelihood_gumbel_r_nnlf
    public :: likelihood_gumbel_l_loglikelihood
    public :: likelihood_gumbel_l_nnlf
    public :: likelihood_uniform_loglikelihood
    public :: likelihood_uniform_nnlf
    public :: likelihood_weibull_loglikelihood
    public :: likelihood_weibull_nnlf
    public :: likelihood_lognormal_loglikelihood
    public :: likelihood_lognormal_nnlf
    public :: likelihood_gamma_loglikelihood
    public :: likelihood_gamma_nnlf
    public :: likelihood_beta_loglikelihood
    public :: likelihood_beta_nnlf
    public :: likelihood_invgamma_loglikelihood
    public :: likelihood_invgamma_nnlf
    public :: likelihood_betaprime_loglikelihood
    public :: likelihood_betaprime_nnlf
    public :: likelihood_burr_loglikelihood
    public :: likelihood_burr_nnlf
    public :: likelihood_burr12_loglikelihood
    public :: likelihood_burr12_nnlf
    public :: likelihood_chi2_loglikelihood
    public :: likelihood_chi2_nnlf
    public :: likelihood_t_loglikelihood
    public :: likelihood_t_nnlf
    public :: likelihood_pareto_loglikelihood
    public :: likelihood_pareto_nnlf
    public :: likelihood_f_loglikelihood
    public :: likelihood_f_nnlf
    public :: likelihood_powerlaw_loglikelihood
    public :: likelihood_powerlaw_nnlf
    public :: likelihood_triang_loglikelihood
    public :: likelihood_triang_nnlf
    public :: likelihood_genpareto_loglikelihood
    public :: likelihood_genpareto_nnlf
    public :: likelihood_arcsine_loglikelihood
    public :: likelihood_arcsine_nnlf
    public :: likelihood_lomax_loglikelihood
    public :: likelihood_lomax_nnlf
    public :: likelihood_chi_loglikelihood
    public :: likelihood_chi_nnlf
    public :: likelihood_maxwell_loglikelihood
    public :: likelihood_maxwell_nnlf
    public :: likelihood_cosine_loglikelihood
    public :: likelihood_cosine_nnlf
    public :: likelihood_semicircular_loglikelihood
    public :: likelihood_semicircular_nnlf
    public :: likelihood_anglit_loglikelihood
    public :: likelihood_anglit_nnlf
    public :: likelihood_moyal_loglikelihood
    public :: likelihood_moyal_nnlf
    public :: likelihood_hypsecant_loglikelihood
    public :: likelihood_hypsecant_nnlf
    public :: likelihood_invgauss_loglikelihood
    public :: likelihood_invgauss_nnlf
    public :: likelihood_levy_loglikelihood
    public :: likelihood_levy_nnlf
    public :: likelihood_loglaplace_loglikelihood
    public :: likelihood_loglaplace_nnlf
    public :: likelihood_bradford_loglikelihood
    public :: likelihood_bradford_nnlf
    public :: likelihood_truncexpon_loglikelihood
    public :: likelihood_truncexpon_nnlf
    public :: likelihood_fisk_loglikelihood
    public :: likelihood_fisk_nnlf
    public :: likelihood_dweibull_loglikelihood
    public :: likelihood_dweibull_nnlf
    public :: likelihood_alpha_loglikelihood
    public :: likelihood_alpha_nnlf
    public :: likelihood_fatiguelife_loglikelihood
    public :: likelihood_fatiguelife_nnlf
    public :: likelihood_genlogistic_loglikelihood
    public :: likelihood_genlogistic_nnlf
    public :: likelihood_gennorm_loglikelihood
    public :: likelihood_gennorm_nnlf
    public :: likelihood_nakagami_loglikelihood
    public :: likelihood_nakagami_nnlf
    public :: likelihood_powernorm_loglikelihood
    public :: likelihood_powernorm_nnlf
    public :: likelihood_loggamma_loglikelihood
    public :: likelihood_loggamma_nnlf
    public :: likelihood_wald_loglikelihood
    public :: likelihood_wald_nnlf
    public :: likelihood_gompertz_loglikelihood
    public :: likelihood_gompertz_nnlf
    public :: likelihood_invweibull_loglikelihood
    public :: likelihood_invweibull_nnlf
    public :: likelihood_genhalflogistic_loglikelihood
    public :: likelihood_genhalflogistic_nnlf
    public :: likelihood_exponpow_loglikelihood
    public :: likelihood_exponpow_nnlf
    public :: likelihood_exponweib_loglikelihood
    public :: likelihood_exponweib_nnlf
    public :: likelihood_powerlognorm_loglikelihood
    public :: likelihood_powerlognorm_nnlf
    public :: likelihood_levy_l_loglikelihood
    public :: likelihood_levy_l_nnlf
    public :: likelihood_weibull_max_loglikelihood
    public :: likelihood_weibull_max_nnlf
    public :: likelihood_rdist_loglikelihood
    public :: likelihood_rdist_nnlf
    public :: likelihood_skewcauchy_loglikelihood
    public :: likelihood_skewcauchy_nnlf
    public :: likelihood_dgamma_loglikelihood
    public :: likelihood_dgamma_nnlf
    public :: likelihood_laplace_asymmetric_loglikelihood
    public :: likelihood_laplace_asymmetric_nnlf
    public :: likelihood_truncnorm_loglikelihood
    public :: likelihood_truncnorm_nnlf
    public :: likelihood_loguniform_loglikelihood
    public :: likelihood_loguniform_nnlf
    public :: likelihood_foldnorm_loglikelihood
    public :: likelihood_foldnorm_nnlf
    public :: likelihood_foldcauchy_loglikelihood
    public :: likelihood_foldcauchy_nnlf
    public :: likelihood_recipinvgauss_loglikelihood
    public :: likelihood_recipinvgauss_nnlf
    public :: likelihood_truncpareto_loglikelihood
    public :: likelihood_truncpareto_nnlf
    public :: likelihood_exponnorm_loglikelihood
    public :: likelihood_exponnorm_nnlf
    public :: likelihood_johnsonsb_loglikelihood
    public :: likelihood_johnsonsb_nnlf
    public :: likelihood_johnsonsu_loglikelihood
    public :: likelihood_johnsonsu_nnlf
    public :: likelihood_trapezoid_loglikelihood
    public :: likelihood_trapezoid_nnlf
    public :: likelihood_mielke_loglikelihood
    public :: likelihood_mielke_nnlf
    public :: likelihood_gibrat_loglikelihood
    public :: likelihood_gibrat_nnlf
    public :: likelihood_wrapcauchy_loglikelihood
    public :: likelihood_wrapcauchy_nnlf
    public :: likelihood_genextreme_loglikelihood
    public :: likelihood_genextreme_nnlf
    public :: likelihood_kappa3_loglikelihood
    public :: likelihood_kappa3_nnlf
    public :: likelihood_kappa4_loglikelihood
    public :: likelihood_kappa4_nnlf
    public :: likelihood_truncweibull_min_loglikelihood
    public :: likelihood_truncweibull_min_nnlf
    public :: likelihood_gengamma_loglikelihood
    public :: likelihood_gengamma_nnlf
    public :: likelihood_halfgennorm_loglikelihood
    public :: likelihood_halfgennorm_nnlf
    public :: likelihood_argus_loglikelihood
    public :: likelihood_argus_nnlf
    public :: likelihood_erlang_loglikelihood
    public :: likelihood_erlang_nnlf
    public :: likelihood_crystalball_loglikelihood
    public :: likelihood_crystalball_nnlf
    public :: likelihood_jf_skew_t_loglikelihood
    public :: likelihood_jf_skew_t_nnlf
    public :: likelihood_pearson3_loglikelihood
    public :: likelihood_pearson3_nnlf
    public :: likelihood_rel_breitwigner_loglikelihood
    public :: likelihood_rel_breitwigner_nnlf
    public :: likelihood_genexpon_loglikelihood
    public :: likelihood_genexpon_nnlf
    public :: likelihood_skewnorm_loglikelihood
    public :: likelihood_skewnorm_nnlf
    public :: likelihood_tukeylambda_loglikelihood
    public :: likelihood_tukeylambda_nnlf
    public :: likelihood_rice_loglikelihood
    public :: likelihood_rice_nnlf
    public :: likelihood_dpareto_lognorm_loglikelihood
    public :: likelihood_dpareto_lognorm_nnlf
    public :: likelihood_vonmises_loglikelihood
    public :: likelihood_vonmises_nnlf
    public :: likelihood_vonmises_line_loglikelihood
    public :: likelihood_vonmises_line_nnlf
    public :: likelihood_kstwobign_loglikelihood
    public :: likelihood_kstwobign_nnlf
    public :: likelihood_irwinhall_loglikelihood
    public :: likelihood_irwinhall_nnlf
    public :: likelihood_ksone_loglikelihood
    public :: likelihood_ksone_nnlf
    public :: likelihood_kstwo_loglikelihood
    public :: likelihood_kstwo_nnlf
    public :: likelihood_levy_stable_loglikelihood
    public :: likelihood_levy_stable_nnlf
    public :: likelihood_studentized_range_loglikelihood
    public :: likelihood_studentized_range_nnlf
    public :: likelihood_ncx2_loglikelihood
    public :: likelihood_ncx2_nnlf
    public :: likelihood_ncf_loglikelihood
    public :: likelihood_ncf_nnlf
    public :: likelihood_geninvgauss_loglikelihood
    public :: likelihood_geninvgauss_nnlf
    public :: likelihood_norminvgauss_loglikelihood
    public :: likelihood_norminvgauss_nnlf
    public :: likelihood_genhyperbolic_loglikelihood
    public :: likelihood_genhyperbolic_nnlf
    public :: likelihood_nct_loglikelihood
    public :: likelihood_nct_nnlf
    public :: likelihood_gausshyper_loglikelihood
    public :: likelihood_gausshyper_nnlf
    public :: likelihood_landau_loglikelihood
    public :: likelihood_landau_nnlf
contains

    subroutine likelihood_normal_loglikelihood(data, loc, scale, value, status)
        !! Evaluate native normal log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_normal_loglikelihood(data, loc, scale)
        status = 0
    end subroutine likelihood_normal_loglikelihood

    subroutine likelihood_normal_nnlf(data, loc, scale, value, status)
        !! Evaluate native normal negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_normal_nnlf(data, loc, scale)
        status = 0
    end subroutine likelihood_normal_nnlf

    subroutine likelihood_exponential_loglikelihood(data, loc, scale, value, status)
        !! Evaluate native exponential log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_exponential_loglikelihood(data, loc, scale)
        status = 0
    end subroutine likelihood_exponential_loglikelihood

    subroutine likelihood_exponential_nnlf(data, loc, scale, value, status)
        !! Evaluate native exponential negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_exponential_nnlf(data, loc, scale)
        status = 0
    end subroutine likelihood_exponential_nnlf

    subroutine likelihood_logistic_loglikelihood(data, loc, scale, value, status)
        !! Evaluate native logistic log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_logistic_loglikelihood(data, loc, scale)
        status = 0
    end subroutine likelihood_logistic_loglikelihood

    subroutine likelihood_logistic_nnlf(data, loc, scale, value, status)
        !! Evaluate native logistic negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_logistic_nnlf(data, loc, scale)
        status = 0
    end subroutine likelihood_logistic_nnlf

    subroutine likelihood_laplace_loglikelihood(data, loc, scale, value, status)
        !! Evaluate native laplace log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_laplace_loglikelihood(data, loc, scale)
        status = 0
    end subroutine likelihood_laplace_loglikelihood

    subroutine likelihood_laplace_nnlf(data, loc, scale, value, status)
        !! Evaluate native laplace negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_laplace_nnlf(data, loc, scale)
        status = 0
    end subroutine likelihood_laplace_nnlf

    subroutine likelihood_cauchy_loglikelihood(data, loc, scale, value, status)
        !! Evaluate native cauchy log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_cauchy_loglikelihood(data, loc, scale)
        status = 0
    end subroutine likelihood_cauchy_loglikelihood

    subroutine likelihood_cauchy_nnlf(data, loc, scale, value, status)
        !! Evaluate native cauchy negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_cauchy_nnlf(data, loc, scale)
        status = 0
    end subroutine likelihood_cauchy_nnlf

    subroutine likelihood_rayleigh_loglikelihood(data, loc, scale, value, status)
        !! Evaluate native rayleigh log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_rayleigh_loglikelihood(data, loc, scale)
        status = 0
    end subroutine likelihood_rayleigh_loglikelihood

    subroutine likelihood_rayleigh_nnlf(data, loc, scale, value, status)
        !! Evaluate native rayleigh negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_rayleigh_nnlf(data, loc, scale)
        status = 0
    end subroutine likelihood_rayleigh_nnlf

    subroutine likelihood_halfnorm_loglikelihood(data, loc, scale, value, status)
        !! Evaluate native halfnorm log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_halfnorm_loglikelihood(data, loc, scale)
        status = 0
    end subroutine likelihood_halfnorm_loglikelihood

    subroutine likelihood_halfnorm_nnlf(data, loc, scale, value, status)
        !! Evaluate native halfnorm negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_halfnorm_nnlf(data, loc, scale)
        status = 0
    end subroutine likelihood_halfnorm_nnlf

    subroutine likelihood_halfcauchy_loglikelihood(data, loc, scale, value, status)
        !! Evaluate native halfcauchy log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_halfcauchy_loglikelihood(data, loc, scale)
        status = 0
    end subroutine likelihood_halfcauchy_loglikelihood

    subroutine likelihood_halfcauchy_nnlf(data, loc, scale, value, status)
        !! Evaluate native halfcauchy negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_halfcauchy_nnlf(data, loc, scale)
        status = 0
    end subroutine likelihood_halfcauchy_nnlf

    subroutine likelihood_halflogistic_loglikelihood(data, loc, scale, value, status)
        !! Evaluate native halflogistic log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_halflogistic_loglikelihood(data, loc, scale)
        status = 0
    end subroutine likelihood_halflogistic_loglikelihood

    subroutine likelihood_halflogistic_nnlf(data, loc, scale, value, status)
        !! Evaluate native halflogistic negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_halflogistic_nnlf(data, loc, scale)
        status = 0
    end subroutine likelihood_halflogistic_nnlf

    subroutine likelihood_gumbel_r_loglikelihood(data, loc, scale, value, status)
        !! Evaluate native gumbel_r log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_gumbel_r_loglikelihood(data, loc, scale)
        status = 0
    end subroutine likelihood_gumbel_r_loglikelihood

    subroutine likelihood_gumbel_r_nnlf(data, loc, scale, value, status)
        !! Evaluate native gumbel_r negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_gumbel_r_nnlf(data, loc, scale)
        status = 0
    end subroutine likelihood_gumbel_r_nnlf

    subroutine likelihood_gumbel_l_loglikelihood(data, loc, scale, value, status)
        !! Evaluate native gumbel_l log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_gumbel_l_loglikelihood(data, loc, scale)
        status = 0
    end subroutine likelihood_gumbel_l_loglikelihood

    subroutine likelihood_gumbel_l_nnlf(data, loc, scale, value, status)
        !! Evaluate native gumbel_l negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_gumbel_l_nnlf(data, loc, scale)
        status = 0
    end subroutine likelihood_gumbel_l_nnlf

    subroutine likelihood_uniform_loglikelihood(data, loc, scale, value, status)
        !! Evaluate native uniform log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_uniform_loglikelihood(data, loc, scale)
        status = 0
    end subroutine likelihood_uniform_loglikelihood

    subroutine likelihood_uniform_nnlf(data, loc, scale, value, status)
        !! Evaluate native uniform negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_uniform_nnlf(data, loc, scale)
        status = 0
    end subroutine likelihood_uniform_nnlf

    subroutine likelihood_weibull_loglikelihood(data, c, loc, scale, value, status)
        !! Evaluate native weibull log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: c !! shape parameter, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_weibull_loglikelihood(data, c, loc, scale)
        status = 0
    end subroutine likelihood_weibull_loglikelihood

    subroutine likelihood_weibull_nnlf(data, c, loc, scale, value, status)
        !! Evaluate native weibull negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: c !! shape parameter, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_weibull_nnlf(data, c, loc, scale)
        status = 0
    end subroutine likelihood_weibull_nnlf

    subroutine likelihood_lognormal_loglikelihood(data, s, loc, scale, value, status)
        !! Evaluate native lognormal log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: s !! log-space shape, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_lognormal_loglikelihood(data, s, loc, scale)
        status = 0
    end subroutine likelihood_lognormal_loglikelihood

    subroutine likelihood_lognormal_nnlf(data, s, loc, scale, value, status)
        !! Evaluate native lognormal negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: s !! log-space shape, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_lognormal_nnlf(data, s, loc, scale)
        status = 0
    end subroutine likelihood_lognormal_nnlf

    subroutine likelihood_gamma_loglikelihood(data, a, loc, scale, value, status)
        !! Evaluate native gamma log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: a !! shape parameter, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_gamma_loglikelihood(data, a, loc, scale)
        status = 0
    end subroutine likelihood_gamma_loglikelihood

    subroutine likelihood_gamma_nnlf(data, a, loc, scale, value, status)
        !! Evaluate native gamma negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: a !! shape parameter, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_gamma_nnlf(data, a, loc, scale)
        status = 0
    end subroutine likelihood_gamma_nnlf

    subroutine likelihood_beta_loglikelihood(data, a, b, loc, scale, value, status)
        !! Evaluate native beta log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: a !! first shape parameter, > 0
        real(dp), intent(in) :: b !! second shape parameter, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_beta_loglikelihood(data, a, b, loc, scale)
        status = 0
    end subroutine likelihood_beta_loglikelihood

    subroutine likelihood_beta_nnlf(data, a, b, loc, scale, value, status)
        !! Evaluate native beta negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: a !! first shape parameter, > 0
        real(dp), intent(in) :: b !! second shape parameter, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_beta_nnlf(data, a, b, loc, scale)
        status = 0
    end subroutine likelihood_beta_nnlf

    subroutine likelihood_invgamma_loglikelihood(data, a, loc, scale, value, status)
        !! Evaluate native invgamma log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! positive inverse-gamma shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_invgamma_loglikelihood(data, a, loc, scale)
        status = 0
    end subroutine likelihood_invgamma_loglikelihood

    subroutine likelihood_invgamma_nnlf(data, a, loc, scale, value, status)
        !! Evaluate native invgamma negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! positive inverse-gamma shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_invgamma_nnlf(data, a, loc, scale)
        status = 0
    end subroutine likelihood_invgamma_nnlf

    subroutine likelihood_betaprime_loglikelihood(data, a, b, loc, scale, value, status)
        !! Evaluate native betaprime log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! positive first beta-prime shape parameter
        real(dp), intent(in) :: b !! positive second beta-prime shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_betaprime_loglikelihood(data, a, b, loc, scale)
        status = 0
    end subroutine likelihood_betaprime_loglikelihood

    subroutine likelihood_betaprime_nnlf(data, a, b, loc, scale, value, status)
        !! Evaluate native betaprime negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! positive first beta-prime shape parameter
        real(dp), intent(in) :: b !! positive second beta-prime shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_betaprime_nnlf(data, a, b, loc, scale)
        status = 0
    end subroutine likelihood_betaprime_nnlf

    subroutine likelihood_burr_loglikelihood(data, c, d, loc, scale, value, status)
        !! Evaluate native burr log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive finite first Burr shape parameter
        real(dp), intent(in) :: d !! positive finite second Burr shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_burr_loglikelihood(data, c, d, loc, scale)
        status = 0
    end subroutine likelihood_burr_loglikelihood

    subroutine likelihood_burr_nnlf(data, c, d, loc, scale, value, status)
        !! Evaluate native burr negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive finite first Burr shape parameter
        real(dp), intent(in) :: d !! positive finite second Burr shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_burr_nnlf(data, c, d, loc, scale)
        status = 0
    end subroutine likelihood_burr_nnlf

    subroutine likelihood_burr12_loglikelihood(data, c, d, loc, scale, value, status)
        !! Evaluate native burr12 log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive first Burr-XII shape parameter
        real(dp), intent(in) :: d !! positive second Burr-XII shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_burr12_loglikelihood(data, c, d, loc, scale)
        status = 0
    end subroutine likelihood_burr12_loglikelihood

    subroutine likelihood_burr12_nnlf(data, c, d, loc, scale, value, status)
        !! Evaluate native burr12 negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive first Burr-XII shape parameter
        real(dp), intent(in) :: d !! positive second Burr-XII shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_burr12_nnlf(data, c, d, loc, scale)
        status = 0
    end subroutine likelihood_burr12_nnlf

    subroutine likelihood_chi2_loglikelihood(data, df, loc, scale, value, status)
        !! Evaluate native chi2 log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: df !! degrees of freedom, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_chi2_loglikelihood(data, df, loc, scale)
        status = 0
    end subroutine likelihood_chi2_loglikelihood

    subroutine likelihood_chi2_nnlf(data, df, loc, scale, value, status)
        !! Evaluate native chi2 negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: df !! degrees of freedom, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_chi2_nnlf(data, df, loc, scale)
        status = 0
    end subroutine likelihood_chi2_nnlf

    subroutine likelihood_t_loglikelihood(data, df, loc, scale, value, status)
        !! Evaluate native t log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: df !! degrees of freedom, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_t_loglikelihood(data, df, loc, scale)
        status = 0
    end subroutine likelihood_t_loglikelihood

    subroutine likelihood_t_nnlf(data, df, loc, scale, value, status)
        !! Evaluate native t negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: df !! degrees of freedom, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_t_nnlf(data, df, loc, scale)
        status = 0
    end subroutine likelihood_t_nnlf

    subroutine likelihood_pareto_loglikelihood(data, b, loc, scale, value, status)
        !! Evaluate native pareto log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: b !! shape parameter, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_pareto_loglikelihood(data, b, loc, scale)
        status = 0
    end subroutine likelihood_pareto_loglikelihood

    subroutine likelihood_pareto_nnlf(data, b, loc, scale, value, status)
        !! Evaluate native pareto negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: b !! shape parameter, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_pareto_nnlf(data, b, loc, scale)
        status = 0
    end subroutine likelihood_pareto_nnlf

    subroutine likelihood_f_loglikelihood(data, dfn, dfd, loc, scale, value, status)
        !! Evaluate native f log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: dfn !! numerator degrees of freedom, > 0
        real(dp), intent(in) :: dfd !! denominator degrees of freedom, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_f_loglikelihood(data, dfn, dfd, loc, scale)
        status = 0
    end subroutine likelihood_f_loglikelihood

    subroutine likelihood_f_nnlf(data, dfn, dfd, loc, scale, value, status)
        !! Evaluate native f negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: dfn !! numerator degrees of freedom, > 0
        real(dp), intent(in) :: dfd !! denominator degrees of freedom, > 0
        real(dp), intent(in) :: loc !! location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_f_nnlf(data, dfn, dfd, loc, scale)
        status = 0
    end subroutine likelihood_f_nnlf

    subroutine likelihood_powerlaw_loglikelihood(data, a, loc, scale, value, status)
        !! Evaluate native powerlaw log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: a !! positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_powerlaw_loglikelihood(data, a, loc, scale)
        status = 0
    end subroutine likelihood_powerlaw_loglikelihood

    subroutine likelihood_powerlaw_nnlf(data, a, loc, scale, value, status)
        !! Evaluate native powerlaw negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: a !! positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_powerlaw_nnlf(data, a, loc, scale)
        status = 0
    end subroutine likelihood_powerlaw_nnlf

    subroutine likelihood_triang_loglikelihood(data, c, loc, scale, value, status)
        !! Evaluate native triang log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: c !! standardized mode in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_triang_loglikelihood(data, c, loc, scale)
        status = 0
    end subroutine likelihood_triang_loglikelihood

    subroutine likelihood_triang_nnlf(data, c, loc, scale, value, status)
        !! Evaluate native triang negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: c !! standardized mode in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_triang_nnlf(data, c, loc, scale)
        status = 0
    end subroutine likelihood_triang_nnlf

    subroutine likelihood_genpareto_loglikelihood(data, c, loc, scale, value, status)
        !! Evaluate native genpareto log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: c !! finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_genpareto_loglikelihood(data, c, loc, scale)
        status = 0
    end subroutine likelihood_genpareto_loglikelihood

    subroutine likelihood_genpareto_nnlf(data, c, loc, scale, value, status)
        !! Evaluate native genpareto negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: c !! finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_genpareto_nnlf(data, c, loc, scale)
        status = 0
    end subroutine likelihood_genpareto_nnlf

    subroutine likelihood_arcsine_loglikelihood(data, loc, scale, value, status)
        !! Evaluate native arcsine log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_arcsine_loglikelihood(data, loc, scale)
        status = 0
    end subroutine likelihood_arcsine_loglikelihood

    subroutine likelihood_arcsine_nnlf(data, loc, scale, value, status)
        !! Evaluate native arcsine negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_arcsine_nnlf(data, loc, scale)
        status = 0
    end subroutine likelihood_arcsine_nnlf

    subroutine likelihood_lomax_loglikelihood(data, c, loc, scale, value, status)
        !! Evaluate native lomax log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: c !! positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_lomax_loglikelihood(data, c, loc, scale)
        status = 0
    end subroutine likelihood_lomax_loglikelihood

    subroutine likelihood_lomax_nnlf(data, c, loc, scale, value, status)
        !! Evaluate native lomax negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: c !! positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_lomax_nnlf(data, c, loc, scale)
        status = 0
    end subroutine likelihood_lomax_nnlf

    subroutine likelihood_chi_loglikelihood(data, df, loc, scale, value, status)
        !! Evaluate native chi log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: df !! degrees of freedom, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_chi_loglikelihood(data, df, loc, scale)
        status = 0
    end subroutine likelihood_chi_loglikelihood

    subroutine likelihood_chi_nnlf(data, df, loc, scale, value, status)
        !! Evaluate native chi negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: df !! degrees of freedom, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_chi_nnlf(data, df, loc, scale)
        status = 0
    end subroutine likelihood_chi_nnlf

    subroutine likelihood_maxwell_loglikelihood(data, loc, scale, value, status)
        !! Evaluate native maxwell log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_maxwell_loglikelihood(data, loc, scale)
        status = 0
    end subroutine likelihood_maxwell_loglikelihood

    subroutine likelihood_maxwell_nnlf(data, loc, scale, value, status)
        !! Evaluate native maxwell negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_maxwell_nnlf(data, loc, scale)
        status = 0
    end subroutine likelihood_maxwell_nnlf

    subroutine likelihood_cosine_loglikelihood(data, loc, scale, value, status)
        !! Evaluate native cosine log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_cosine_loglikelihood(data, loc, scale)
        status = 0
    end subroutine likelihood_cosine_loglikelihood

    subroutine likelihood_cosine_nnlf(data, loc, scale, value, status)
        !! Evaluate native cosine negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_cosine_nnlf(data, loc, scale)
        status = 0
    end subroutine likelihood_cosine_nnlf

    subroutine likelihood_semicircular_loglikelihood(data, loc, scale, value, status)
        !! Evaluate native semicircular log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_semicircular_loglikelihood(data, loc, scale)
        status = 0
    end subroutine likelihood_semicircular_loglikelihood

    subroutine likelihood_semicircular_nnlf(data, loc, scale, value, status)
        !! Evaluate native semicircular negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_semicircular_nnlf(data, loc, scale)
        status = 0
    end subroutine likelihood_semicircular_nnlf

    subroutine likelihood_anglit_loglikelihood(data, loc, scale, value, status)
        !! Evaluate native anglit log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_anglit_loglikelihood(data, loc, scale)
        status = 0
    end subroutine likelihood_anglit_loglikelihood

    subroutine likelihood_anglit_nnlf(data, loc, scale, value, status)
        !! Evaluate native anglit negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_anglit_nnlf(data, loc, scale)
        status = 0
    end subroutine likelihood_anglit_nnlf

    subroutine likelihood_moyal_loglikelihood(data, loc, scale, value, status)
        !! Evaluate native moyal log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_moyal_loglikelihood(data, loc, scale)
        status = 0
    end subroutine likelihood_moyal_loglikelihood

    subroutine likelihood_moyal_nnlf(data, loc, scale, value, status)
        !! Evaluate native moyal negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_moyal_nnlf(data, loc, scale)
        status = 0
    end subroutine likelihood_moyal_nnlf

    subroutine likelihood_hypsecant_loglikelihood(data, loc, scale, value, status)
        !! Evaluate native hypsecant log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_hypsecant_loglikelihood(data, loc, scale)
        status = 0
    end subroutine likelihood_hypsecant_loglikelihood

    subroutine likelihood_hypsecant_nnlf(data, loc, scale, value, status)
        !! Evaluate native hypsecant negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_hypsecant_nnlf(data, loc, scale)
        status = 0
    end subroutine likelihood_hypsecant_nnlf

    subroutine likelihood_invgauss_loglikelihood(data, mu_shape, loc, scale, value, status)
        !! Evaluate native invgauss log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: mu_shape !! positive inverse-Gaussian shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_invgauss_loglikelihood(data, mu_shape, loc, scale)
        status = 0
    end subroutine likelihood_invgauss_loglikelihood

    subroutine likelihood_invgauss_nnlf(data, mu_shape, loc, scale, value, status)
        !! Evaluate native invgauss negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: mu_shape !! positive inverse-Gaussian shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_invgauss_nnlf(data, mu_shape, loc, scale)
        status = 0
    end subroutine likelihood_invgauss_nnlf

    subroutine likelihood_levy_loglikelihood(data, loc, scale, value, status)
        !! Evaluate native levy log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_levy_loglikelihood(data, loc, scale)
        status = 0
    end subroutine likelihood_levy_loglikelihood

    subroutine likelihood_levy_nnlf(data, loc, scale, value, status)
        !! Evaluate native levy negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_levy_nnlf(data, loc, scale)
        status = 0
    end subroutine likelihood_levy_nnlf

    subroutine likelihood_loglaplace_loglikelihood(data, c, loc, scale, value, status)
        !! Evaluate native loglaplace log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive log-Laplace shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_loglaplace_loglikelihood(data, c, loc, scale)
        status = 0
    end subroutine likelihood_loglaplace_loglikelihood

    subroutine likelihood_loglaplace_nnlf(data, c, loc, scale, value, status)
        !! Evaluate native loglaplace negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive log-Laplace shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_loglaplace_nnlf(data, c, loc, scale)
        status = 0
    end subroutine likelihood_loglaplace_nnlf

    subroutine likelihood_bradford_loglikelihood(data, c, loc, scale, value, status)
        !! Evaluate native bradford log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive Bradford shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_bradford_loglikelihood(data, c, loc, scale)
        status = 0
    end subroutine likelihood_bradford_loglikelihood

    subroutine likelihood_bradford_nnlf(data, c, loc, scale, value, status)
        !! Evaluate native bradford negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive Bradford shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_bradford_nnlf(data, c, loc, scale)
        status = 0
    end subroutine likelihood_bradford_nnlf

    subroutine likelihood_truncexpon_loglikelihood(data, b, loc, scale, value, status)
        !! Evaluate native truncexpon log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: b !! positive standardized upper endpoint
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_truncexpon_loglikelihood(data, b, loc, scale)
        status = 0
    end subroutine likelihood_truncexpon_loglikelihood

    subroutine likelihood_truncexpon_nnlf(data, b, loc, scale, value, status)
        !! Evaluate native truncexpon negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: b !! positive standardized upper endpoint
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_truncexpon_nnlf(data, b, loc, scale)
        status = 0
    end subroutine likelihood_truncexpon_nnlf

    subroutine likelihood_fisk_loglikelihood(data, c, loc, scale, value, status)
        !! Evaluate native fisk log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive Fisk shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_fisk_loglikelihood(data, c, loc, scale)
        status = 0
    end subroutine likelihood_fisk_loglikelihood

    subroutine likelihood_fisk_nnlf(data, c, loc, scale, value, status)
        !! Evaluate native fisk negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive Fisk shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_fisk_nnlf(data, c, loc, scale)
        status = 0
    end subroutine likelihood_fisk_nnlf

    subroutine likelihood_dweibull_loglikelihood(data, c, loc, scale, value, status)
        !! Evaluate native dweibull log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive double-Weibull shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_dweibull_loglikelihood(data, c, loc, scale)
        status = 0
    end subroutine likelihood_dweibull_loglikelihood

    subroutine likelihood_dweibull_nnlf(data, c, loc, scale, value, status)
        !! Evaluate native dweibull negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive double-Weibull shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_dweibull_nnlf(data, c, loc, scale)
        status = 0
    end subroutine likelihood_dweibull_nnlf

    subroutine likelihood_alpha_loglikelihood(data, a, loc, scale, value, status)
        !! Evaluate native alpha log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! positive alpha shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_alpha_loglikelihood(data, a, loc, scale)
        status = 0
    end subroutine likelihood_alpha_loglikelihood

    subroutine likelihood_alpha_nnlf(data, a, loc, scale, value, status)
        !! Evaluate native alpha negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! positive alpha shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_alpha_nnlf(data, a, loc, scale)
        status = 0
    end subroutine likelihood_alpha_nnlf

    subroutine likelihood_fatiguelife_loglikelihood(data, c, loc, scale, value, status)
        !! Evaluate native fatiguelife log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive fatigue-life shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_fatiguelife_loglikelihood(data, c, loc, scale)
        status = 0
    end subroutine likelihood_fatiguelife_loglikelihood

    subroutine likelihood_fatiguelife_nnlf(data, c, loc, scale, value, status)
        !! Evaluate native fatiguelife negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive fatigue-life shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_fatiguelife_nnlf(data, c, loc, scale)
        status = 0
    end subroutine likelihood_fatiguelife_nnlf

    subroutine likelihood_genlogistic_loglikelihood(data, c, loc, scale, value, status)
        !! Evaluate native genlogistic log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive generalized-logistic shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_genlogistic_loglikelihood(data, c, loc, scale)
        status = 0
    end subroutine likelihood_genlogistic_loglikelihood

    subroutine likelihood_genlogistic_nnlf(data, c, loc, scale, value, status)
        !! Evaluate native genlogistic negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive generalized-logistic shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_genlogistic_nnlf(data, c, loc, scale)
        status = 0
    end subroutine likelihood_genlogistic_nnlf

    subroutine likelihood_gennorm_loglikelihood(data, beta, loc, scale, value, status)
        !! Evaluate native gennorm log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: beta !! positive generalized-normal shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_gennorm_loglikelihood(data, beta, loc, scale)
        status = 0
    end subroutine likelihood_gennorm_loglikelihood

    subroutine likelihood_gennorm_nnlf(data, beta, loc, scale, value, status)
        !! Evaluate native gennorm negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: beta !! positive generalized-normal shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_gennorm_nnlf(data, beta, loc, scale)
        status = 0
    end subroutine likelihood_gennorm_nnlf

    subroutine likelihood_nakagami_loglikelihood(data, nu, loc, scale, value, status)
        !! Evaluate native nakagami log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: nu !! positive Nakagami shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_nakagami_loglikelihood(data, nu, loc, scale)
        status = 0
    end subroutine likelihood_nakagami_loglikelihood

    subroutine likelihood_nakagami_nnlf(data, nu, loc, scale, value, status)
        !! Evaluate native nakagami negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: nu !! positive Nakagami shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_nakagami_nnlf(data, nu, loc, scale)
        status = 0
    end subroutine likelihood_nakagami_nnlf

    subroutine likelihood_powernorm_loglikelihood(data, c, loc, scale, value, status)
        !! Evaluate native powernorm log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive power-normal shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_powernorm_loglikelihood(data, c, loc, scale)
        status = 0
    end subroutine likelihood_powernorm_loglikelihood

    subroutine likelihood_powernorm_nnlf(data, c, loc, scale, value, status)
        !! Evaluate native powernorm negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive power-normal shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_powernorm_nnlf(data, c, loc, scale)
        status = 0
    end subroutine likelihood_powernorm_nnlf

    subroutine likelihood_loggamma_loglikelihood(data, c, loc, scale, value, status)
        !! Evaluate native loggamma log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive log-gamma shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_loggamma_loglikelihood(data, c, loc, scale)
        status = 0
    end subroutine likelihood_loggamma_loglikelihood

    subroutine likelihood_loggamma_nnlf(data, c, loc, scale, value, status)
        !! Evaluate native loggamma negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive log-gamma shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_loggamma_nnlf(data, c, loc, scale)
        status = 0
    end subroutine likelihood_loggamma_nnlf

    subroutine likelihood_wald_loglikelihood(data, loc, scale, value, status)
        !! Evaluate native wald log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_wald_loglikelihood(data, loc, scale)
        status = 0
    end subroutine likelihood_wald_loglikelihood

    subroutine likelihood_wald_nnlf(data, loc, scale, value, status)
        !! Evaluate native wald negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_wald_nnlf(data, loc, scale)
        status = 0
    end subroutine likelihood_wald_nnlf

    subroutine likelihood_gompertz_loglikelihood(data, c, loc, scale, value, status)
        !! Evaluate native gompertz log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive Gompertz shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_gompertz_loglikelihood(data, c, loc, scale)
        status = 0
    end subroutine likelihood_gompertz_loglikelihood

    subroutine likelihood_gompertz_nnlf(data, c, loc, scale, value, status)
        !! Evaluate native gompertz negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive Gompertz shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_gompertz_nnlf(data, c, loc, scale)
        status = 0
    end subroutine likelihood_gompertz_nnlf

    subroutine likelihood_invweibull_loglikelihood(data, c, loc, scale, value, status)
        !! Evaluate native invweibull log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive inverse-Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_invweibull_loglikelihood(data, c, loc, scale)
        status = 0
    end subroutine likelihood_invweibull_loglikelihood

    subroutine likelihood_invweibull_nnlf(data, c, loc, scale, value, status)
        !! Evaluate native invweibull negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive inverse-Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_invweibull_nnlf(data, c, loc, scale)
        status = 0
    end subroutine likelihood_invweibull_nnlf

    subroutine likelihood_genhalflogistic_loglikelihood(data, c, loc, scale, value, status)
        !! Evaluate native genhalflogistic log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive generalized half-logistic shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_genhalflogistic_loglikelihood(data, c, loc, scale)
        status = 0
    end subroutine likelihood_genhalflogistic_loglikelihood

    subroutine likelihood_genhalflogistic_nnlf(data, c, loc, scale, value, status)
        !! Evaluate native genhalflogistic negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive generalized half-logistic shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_genhalflogistic_nnlf(data, c, loc, scale)
        status = 0
    end subroutine likelihood_genhalflogistic_nnlf

    subroutine likelihood_exponpow_loglikelihood(data, b, loc, scale, value, status)
        !! Evaluate native exponpow log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: b !! positive exponential-power shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_exponpow_loglikelihood(data, b, loc, scale)
        status = 0
    end subroutine likelihood_exponpow_loglikelihood

    subroutine likelihood_exponpow_nnlf(data, b, loc, scale, value, status)
        !! Evaluate native exponpow negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: b !! positive exponential-power shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_exponpow_nnlf(data, b, loc, scale)
        status = 0
    end subroutine likelihood_exponpow_nnlf

    subroutine likelihood_exponweib_loglikelihood(data, a, c, loc, scale, value, status)
        !! Evaluate native exponweib log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! positive exponentiation shape parameter
        real(dp), intent(in) :: c !! positive Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_exponweib_loglikelihood(data, a, c, loc, scale)
        status = 0
    end subroutine likelihood_exponweib_loglikelihood

    subroutine likelihood_exponweib_nnlf(data, a, c, loc, scale, value, status)
        !! Evaluate native exponweib negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! positive exponentiation shape parameter
        real(dp), intent(in) :: c !! positive Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_exponweib_nnlf(data, a, c, loc, scale)
        status = 0
    end subroutine likelihood_exponweib_nnlf

    subroutine likelihood_powerlognorm_loglikelihood(data, c, s, loc, scale, value, status)
        !! Evaluate native powerlognorm log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive power shape parameter
        real(dp), intent(in) :: s !! positive lognormal shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_powerlognorm_loglikelihood(data, c, s, loc, scale)
        status = 0
    end subroutine likelihood_powerlognorm_loglikelihood

    subroutine likelihood_powerlognorm_nnlf(data, c, s, loc, scale, value, status)
        !! Evaluate native powerlognorm negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive power shape parameter
        real(dp), intent(in) :: s !! positive lognormal shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_powerlognorm_nnlf(data, c, s, loc, scale)
        status = 0
    end subroutine likelihood_powerlognorm_nnlf

    subroutine likelihood_levy_l_loglikelihood(data, loc, scale, value, status)
        !! Evaluate native levy_l log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: loc !! upper support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_levy_l_loglikelihood(data, loc, scale)
        status = 0
    end subroutine likelihood_levy_l_loglikelihood

    subroutine likelihood_levy_l_nnlf(data, loc, scale, value, status)
        !! Evaluate native levy_l negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: loc !! upper support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_levy_l_nnlf(data, loc, scale)
        status = 0
    end subroutine likelihood_levy_l_nnlf

    subroutine likelihood_weibull_max_loglikelihood(data, c, loc, scale, value, status)
        !! Evaluate native weibull_max log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive Weibull-maximum shape parameter
        real(dp), intent(in) :: loc !! upper support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_weibull_max_loglikelihood(data, c, loc, scale)
        status = 0
    end subroutine likelihood_weibull_max_loglikelihood

    subroutine likelihood_weibull_max_nnlf(data, c, loc, scale, value, status)
        !! Evaluate native weibull_max negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive Weibull-maximum shape parameter
        real(dp), intent(in) :: loc !! upper support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_weibull_max_nnlf(data, c, loc, scale)
        status = 0
    end subroutine likelihood_weibull_max_nnlf

    subroutine likelihood_rdist_loglikelihood(data, c, loc, scale, value, status)
        !! Evaluate native rdist log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive R-distribution shape parameter
        real(dp), intent(in) :: loc !! center of support required at this boundary
        real(dp), intent(in) :: scale !! positive half-width required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_rdist_loglikelihood(data, c, loc, scale)
        status = 0
    end subroutine likelihood_rdist_loglikelihood

    subroutine likelihood_rdist_nnlf(data, c, loc, scale, value, status)
        !! Evaluate native rdist negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive R-distribution shape parameter
        real(dp), intent(in) :: loc !! center of support required at this boundary
        real(dp), intent(in) :: scale !! positive half-width required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_rdist_nnlf(data, c, loc, scale)
        status = 0
    end subroutine likelihood_rdist_nnlf

    subroutine likelihood_skewcauchy_loglikelihood(data, a, loc, scale, value, status)
        !! Evaluate native skewcauchy log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! skewness parameter strictly between -1 and 1
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_skewcauchy_loglikelihood(data, a, loc, scale)
        status = 0
    end subroutine likelihood_skewcauchy_loglikelihood

    subroutine likelihood_skewcauchy_nnlf(data, a, loc, scale, value, status)
        !! Evaluate native skewcauchy negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! skewness parameter strictly between -1 and 1
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_skewcauchy_nnlf(data, a, loc, scale)
        status = 0
    end subroutine likelihood_skewcauchy_nnlf

    subroutine likelihood_dgamma_loglikelihood(data, a, loc, scale, value, status)
        !! Evaluate native dgamma log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_dgamma_loglikelihood(data, a, loc, scale)
        status = 0
    end subroutine likelihood_dgamma_loglikelihood

    subroutine likelihood_dgamma_nnlf(data, a, loc, scale, value, status)
        !! Evaluate native dgamma negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_dgamma_nnlf(data, a, loc, scale)
        status = 0
    end subroutine likelihood_dgamma_nnlf

    subroutine likelihood_laplace_asymmetric_loglikelihood(data, kappa, loc, scale, value, status)
        !! Evaluate native laplace_asymmetric log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: kappa !! positive finite asymmetry parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_laplace_asymmetric_loglikelihood(data, kappa, loc, scale)
        status = 0
    end subroutine likelihood_laplace_asymmetric_loglikelihood

    subroutine likelihood_laplace_asymmetric_nnlf(data, kappa, loc, scale, value, status)
        !! Evaluate native laplace_asymmetric negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: kappa !! positive finite asymmetry parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_laplace_asymmetric_nnlf(data, kappa, loc, scale)
        status = 0
    end subroutine likelihood_laplace_asymmetric_nnlf

    subroutine likelihood_truncnorm_loglikelihood(data, a, b, loc, scale, value, status)
        !! Evaluate native truncnorm log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! finite standardized lower truncation point
        real(dp), intent(in) :: b !! finite standardized upper truncation point greater than a
        real(dp), intent(in) :: loc !! parent-normal location required at this boundary
        real(dp), intent(in) :: scale !! parent-normal standard deviation required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_truncnorm_loglikelihood(data, a, b, loc, scale)
        status = 0
    end subroutine likelihood_truncnorm_loglikelihood

    subroutine likelihood_truncnorm_nnlf(data, a, b, loc, scale, value, status)
        !! Evaluate native truncnorm negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! finite standardized lower truncation point
        real(dp), intent(in) :: b !! finite standardized upper truncation point greater than a
        real(dp), intent(in) :: loc !! parent-normal location required at this boundary
        real(dp), intent(in) :: scale !! parent-normal standard deviation required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_truncnorm_nnlf(data, a, b, loc, scale)
        status = 0
    end subroutine likelihood_truncnorm_nnlf

    subroutine likelihood_loguniform_loglikelihood(data, a, b, loc, scale, value, status)
        !! Evaluate native loguniform log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! positive finite standardized lower endpoint
        real(dp), intent(in) :: b !! finite standardized upper endpoint greater than a
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_loguniform_loglikelihood(data, a, b, loc, scale)
        status = 0
    end subroutine likelihood_loguniform_loglikelihood

    subroutine likelihood_loguniform_nnlf(data, a, b, loc, scale, value, status)
        !! Evaluate native loguniform negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! positive finite standardized lower endpoint
        real(dp), intent(in) :: b !! finite standardized upper endpoint greater than a
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_loguniform_nnlf(data, a, b, loc, scale)
        status = 0
    end subroutine likelihood_loguniform_nnlf

    subroutine likelihood_foldnorm_loglikelihood(data, c, loc, scale, value, status)
        !! Evaluate native foldnorm log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_foldnorm_loglikelihood(data, c, loc, scale)
        status = 0
    end subroutine likelihood_foldnorm_loglikelihood

    subroutine likelihood_foldnorm_nnlf(data, c, loc, scale, value, status)
        !! Evaluate native foldnorm negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_foldnorm_nnlf(data, c, loc, scale)
        status = 0
    end subroutine likelihood_foldnorm_nnlf

    subroutine likelihood_foldcauchy_loglikelihood(data, c, loc, scale, value, status)
        !! Evaluate native foldcauchy log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_foldcauchy_loglikelihood(data, c, loc, scale)
        status = 0
    end subroutine likelihood_foldcauchy_loglikelihood

    subroutine likelihood_foldcauchy_nnlf(data, c, loc, scale, value, status)
        !! Evaluate native foldcauchy negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_foldcauchy_nnlf(data, c, loc, scale)
        status = 0
    end subroutine likelihood_foldcauchy_nnlf

    subroutine likelihood_recipinvgauss_loglikelihood(data, mu_shape, loc, scale, value, status)
        !! Evaluate native recipinvgauss log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: mu_shape !! positive reciprocal inverse-Gaussian shape
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_recipinvgauss_loglikelihood(data, mu_shape, loc, scale)
        status = 0
    end subroutine likelihood_recipinvgauss_loglikelihood

    subroutine likelihood_recipinvgauss_nnlf(data, mu_shape, loc, scale, value, status)
        !! Evaluate native recipinvgauss negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: mu_shape !! positive reciprocal inverse-Gaussian shape
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_recipinvgauss_nnlf(data, mu_shape, loc, scale)
        status = 0
    end subroutine likelihood_recipinvgauss_nnlf

    subroutine likelihood_truncpareto_loglikelihood(data, b, c, loc, scale, value, status)
        !! Evaluate native truncpareto log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: b !! finite nonzero Pareto exponent
        real(dp), intent(in) :: c !! standardized upper endpoint greater than one
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_truncpareto_loglikelihood(data, b, c, loc, scale)
        status = 0
    end subroutine likelihood_truncpareto_loglikelihood

    subroutine likelihood_truncpareto_nnlf(data, b, c, loc, scale, value, status)
        !! Evaluate native truncpareto negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: b !! finite nonzero Pareto exponent
        real(dp), intent(in) :: c !! standardized upper endpoint greater than one
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_truncpareto_nnlf(data, b, c, loc, scale)
        status = 0
    end subroutine likelihood_truncpareto_nnlf

    subroutine likelihood_exponnorm_loglikelihood(data, k, loc, scale, value, status)
        !! Evaluate native exponnorm log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: k !! positive exponential-to-normal scale ratio
        real(dp), intent(in) :: loc !! normal-component location required at this boundary
        real(dp), intent(in) :: scale !! normal-component scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_exponnorm_loglikelihood(data, k, loc, scale)
        status = 0
    end subroutine likelihood_exponnorm_loglikelihood

    subroutine likelihood_exponnorm_nnlf(data, k, loc, scale, value, status)
        !! Evaluate native exponnorm negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: k !! positive exponential-to-normal scale ratio
        real(dp), intent(in) :: loc !! normal-component location required at this boundary
        real(dp), intent(in) :: scale !! normal-component scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_exponnorm_nnlf(data, k, loc, scale)
        status = 0
    end subroutine likelihood_exponnorm_nnlf

    subroutine likelihood_johnsonsb_loglikelihood(data, a, b, loc, scale, value, status)
        !! Evaluate native johnsonsb log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! finite first Johnson SB shape parameter
        real(dp), intent(in) :: b !! positive second Johnson SB shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_johnsonsb_loglikelihood(data, a, b, loc, scale)
        status = 0
    end subroutine likelihood_johnsonsb_loglikelihood

    subroutine likelihood_johnsonsb_nnlf(data, a, b, loc, scale, value, status)
        !! Evaluate native johnsonsb negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! finite first Johnson SB shape parameter
        real(dp), intent(in) :: b !! positive second Johnson SB shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_johnsonsb_nnlf(data, a, b, loc, scale)
        status = 0
    end subroutine likelihood_johnsonsb_nnlf

    subroutine likelihood_johnsonsu_loglikelihood(data, a, b, loc, scale, value, status)
        !! Evaluate native johnsonsu log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! finite first Johnson SU shape parameter
        real(dp), intent(in) :: b !! positive second Johnson SU shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_johnsonsu_loglikelihood(data, a, b, loc, scale)
        status = 0
    end subroutine likelihood_johnsonsu_loglikelihood

    subroutine likelihood_johnsonsu_nnlf(data, a, b, loc, scale, value, status)
        !! Evaluate native johnsonsu negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! finite first Johnson SU shape parameter
        real(dp), intent(in) :: b !! positive second Johnson SU shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_johnsonsu_nnlf(data, a, b, loc, scale)
        status = 0
    end subroutine likelihood_johnsonsu_nnlf

    subroutine likelihood_trapezoid_loglikelihood(data, c, d, loc, scale, value, status)
        !! Evaluate native trapezoid log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! standardized left plateau edge in [0,1]
        real(dp), intent(in) :: d !! standardized right plateau edge in [c,1]
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_trapezoid_loglikelihood(data, c, d, loc, scale)
        status = 0
    end subroutine likelihood_trapezoid_loglikelihood

    subroutine likelihood_trapezoid_nnlf(data, c, d, loc, scale, value, status)
        !! Evaluate native trapezoid negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! standardized left plateau edge in [0,1]
        real(dp), intent(in) :: d !! standardized right plateau edge in [c,1]
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_trapezoid_nnlf(data, c, d, loc, scale)
        status = 0
    end subroutine likelihood_trapezoid_nnlf

    subroutine likelihood_mielke_loglikelihood(data, k, s, loc, scale, value, status)
        !! Evaluate native mielke log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: k !! positive finite beta-kappa first shape parameter
        real(dp), intent(in) :: s !! positive finite beta-kappa second shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_mielke_loglikelihood(data, k, s, loc, scale)
        status = 0
    end subroutine likelihood_mielke_loglikelihood

    subroutine likelihood_mielke_nnlf(data, k, s, loc, scale, value, status)
        !! Evaluate native mielke negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: k !! positive finite beta-kappa first shape parameter
        real(dp), intent(in) :: s !! positive finite beta-kappa second shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_mielke_nnlf(data, k, s, loc, scale)
        status = 0
    end subroutine likelihood_mielke_nnlf

    subroutine likelihood_gibrat_loglikelihood(data, loc, scale, value, status)
        !! Evaluate native gibrat log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_gibrat_loglikelihood(data, loc, scale)
        status = 0
    end subroutine likelihood_gibrat_loglikelihood

    subroutine likelihood_gibrat_nnlf(data, loc, scale, value, status)
        !! Evaluate native gibrat negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_gibrat_nnlf(data, loc, scale)
        status = 0
    end subroutine likelihood_gibrat_nnlf

    subroutine likelihood_wrapcauchy_loglikelihood(data, c, loc, scale, value, status)
        !! Evaluate native wrapcauchy log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! wrapped-Cauchy concentration parameter in (0,1)
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive angular scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_wrapcauchy_loglikelihood(data, c, loc, scale)
        status = 0
    end subroutine likelihood_wrapcauchy_loglikelihood

    subroutine likelihood_wrapcauchy_nnlf(data, c, loc, scale, value, status)
        !! Evaluate native wrapcauchy negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! wrapped-Cauchy concentration parameter in (0,1)
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive angular scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_wrapcauchy_nnlf(data, c, loc, scale)
        status = 0
    end subroutine likelihood_wrapcauchy_nnlf

    subroutine likelihood_genextreme_loglikelihood(data, c, loc, scale, value, status)
        !! Evaluate native genextreme log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! finite generalized-extreme-value shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_genextreme_loglikelihood(data, c, loc, scale)
        status = 0
    end subroutine likelihood_genextreme_loglikelihood

    subroutine likelihood_genextreme_nnlf(data, c, loc, scale, value, status)
        !! Evaluate native genextreme negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! finite generalized-extreme-value shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_genextreme_nnlf(data, c, loc, scale)
        status = 0
    end subroutine likelihood_genextreme_nnlf

    subroutine likelihood_kappa3_loglikelihood(data, a, loc, scale, value, status)
        !! Evaluate native kappa3 log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! positive finite kappa shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_kappa3_loglikelihood(data, a, loc, scale)
        status = 0
    end subroutine likelihood_kappa3_loglikelihood

    subroutine likelihood_kappa3_nnlf(data, a, loc, scale, value, status)
        !! Evaluate native kappa3 negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! positive finite kappa shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_kappa3_nnlf(data, a, loc, scale)
        status = 0
    end subroutine likelihood_kappa3_nnlf

    subroutine likelihood_kappa4_loglikelihood(data, h, k, loc, scale, value, status)
        !! Evaluate native kappa4 log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: h !! finite first kappa shape parameter
        real(dp), intent(in) :: k !! finite second kappa shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_kappa4_loglikelihood(data, h, k, loc, scale)
        status = 0
    end subroutine likelihood_kappa4_loglikelihood

    subroutine likelihood_kappa4_nnlf(data, h, k, loc, scale, value, status)
        !! Evaluate native kappa4 negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: h !! finite first kappa shape parameter
        real(dp), intent(in) :: k !! finite second kappa shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_kappa4_nnlf(data, h, k, loc, scale)
        status = 0
    end subroutine likelihood_kappa4_nnlf

    subroutine likelihood_truncweibull_min_loglikelihood(data, c, a, b, loc, scale, value, status)
        !! Evaluate native truncweibull_min log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive finite Weibull shape parameter
        real(dp), intent(in) :: a !! standardized lower truncation point, >= 0
        real(dp), intent(in) :: b !! standardized upper truncation point, > a
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_truncweibull_min_loglikelihood(data, c, a, b, loc, scale)
        status = 0
    end subroutine likelihood_truncweibull_min_loglikelihood

    subroutine likelihood_truncweibull_min_nnlf(data, c, a, b, loc, scale, value, status)
        !! Evaluate native truncweibull_min negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: c !! positive finite Weibull shape parameter
        real(dp), intent(in) :: a !! standardized lower truncation point, >= 0
        real(dp), intent(in) :: b !! standardized upper truncation point, > a
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_truncweibull_min_nnlf(data, c, a, b, loc, scale)
        status = 0
    end subroutine likelihood_truncweibull_min_nnlf

    subroutine likelihood_gengamma_loglikelihood(data, a, c, loc, scale, value, status)
        !! Evaluate native gengamma log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! positive finite gamma-shape parameter
        real(dp), intent(in) :: c !! finite nonzero power parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_gengamma_loglikelihood(data, a, c, loc, scale)
        status = 0
    end subroutine likelihood_gengamma_loglikelihood

    subroutine likelihood_gengamma_nnlf(data, a, c, loc, scale, value, status)
        !! Evaluate native gengamma negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! positive finite gamma-shape parameter
        real(dp), intent(in) :: c !! finite nonzero power parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_gengamma_nnlf(data, a, c, loc, scale)
        status = 0
    end subroutine likelihood_gengamma_nnlf

    subroutine likelihood_halfgennorm_loglikelihood(data, beta, loc, scale, value, status)
        !! Evaluate native halfgennorm log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: beta !! positive finite generalized-normal shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_halfgennorm_loglikelihood(data, beta, loc, scale)
        status = 0
    end subroutine likelihood_halfgennorm_loglikelihood

    subroutine likelihood_halfgennorm_nnlf(data, beta, loc, scale, value, status)
        !! Evaluate native halfgennorm negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: beta !! positive finite generalized-normal shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_halfgennorm_nnlf(data, beta, loc, scale)
        status = 0
    end subroutine likelihood_halfgennorm_nnlf

    subroutine likelihood_argus_loglikelihood(data, chi, loc, scale, value, status)
        !! Evaluate native argus log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: chi !! positive finite ARGUS shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! support width, > 0 required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_argus_loglikelihood(data, chi, loc, scale)
        status = 0
    end subroutine likelihood_argus_loglikelihood

    subroutine likelihood_argus_nnlf(data, chi, loc, scale, value, status)
        !! Evaluate native argus negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: chi !! positive finite ARGUS shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! support width, > 0 required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_argus_nnlf(data, chi, loc, scale)
        status = 0
    end subroutine likelihood_argus_nnlf

    subroutine likelihood_erlang_loglikelihood(data, a, loc, scale, value, status)
        !! Evaluate native erlang log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! positive shape; conventionally integer-valued
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_erlang_loglikelihood(data, a, loc, scale)
        status = 0
    end subroutine likelihood_erlang_loglikelihood

    subroutine likelihood_erlang_nnlf(data, a, loc, scale, value, status)
        !! Evaluate native erlang negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! positive shape; conventionally integer-valued
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_erlang_nnlf(data, a, loc, scale)
        status = 0
    end subroutine likelihood_erlang_nnlf

    subroutine likelihood_crystalball_loglikelihood(data, beta, m, loc, scale, value, status)
        !! Evaluate native crystalball log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: beta !! positive tail-transition magnitude
        real(dp), intent(in) :: m !! power-law exponent, > 1
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_crystalball_loglikelihood(data, beta, m, loc, scale)
        status = 0
    end subroutine likelihood_crystalball_loglikelihood

    subroutine likelihood_crystalball_nnlf(data, beta, m, loc, scale, value, status)
        !! Evaluate native crystalball negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: beta !! positive tail-transition magnitude
        real(dp), intent(in) :: m !! power-law exponent, > 1
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_crystalball_nnlf(data, beta, m, loc, scale)
        status = 0
    end subroutine likelihood_crystalball_nnlf

    subroutine likelihood_jf_skew_t_loglikelihood(data, a, b, loc, scale, value, status)
        !! Evaluate native jf_skew_t log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! positive left-shape parameter
        real(dp), intent(in) :: b !! positive right-shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_jf_skew_t_loglikelihood(data, a, b, loc, scale)
        status = 0
    end subroutine likelihood_jf_skew_t_loglikelihood

    subroutine likelihood_jf_skew_t_nnlf(data, a, b, loc, scale, value, status)
        !! Evaluate native jf_skew_t negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! positive left-shape parameter
        real(dp), intent(in) :: b !! positive right-shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_jf_skew_t_nnlf(data, a, b, loc, scale)
        status = 0
    end subroutine likelihood_jf_skew_t_nnlf

    subroutine likelihood_pearson3_loglikelihood(data, skew, loc, scale, value, status)
        !! Evaluate native pearson3 log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: skew !! finite Pearson III skewness parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_pearson3_loglikelihood(data, skew, loc, scale)
        status = 0
    end subroutine likelihood_pearson3_loglikelihood

    subroutine likelihood_pearson3_nnlf(data, skew, loc, scale, value, status)
        !! Evaluate native pearson3 negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: skew !! finite Pearson III skewness parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_pearson3_nnlf(data, skew, loc, scale)
        status = 0
    end subroutine likelihood_pearson3_nnlf

    subroutine likelihood_rel_breitwigner_loglikelihood(data, rho, loc, scale, value, status)
        !! Evaluate native rel_breitwigner log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: rho !! positive resonance-to-width ratio
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_rel_breitwigner_loglikelihood(data, rho, loc, scale)
        status = 0
    end subroutine likelihood_rel_breitwigner_loglikelihood

    subroutine likelihood_rel_breitwigner_nnlf(data, rho, loc, scale, value, status)
        !! Evaluate native rel_breitwigner negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: rho !! positive resonance-to-width ratio
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_rel_breitwigner_nnlf(data, rho, loc, scale)
        status = 0
    end subroutine likelihood_rel_breitwigner_nnlf

    subroutine likelihood_genexpon_loglikelihood(data, a, b, c, loc, scale, value, status)
        !! Evaluate native genexpon log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! positive first rate parameter
        real(dp), intent(in) :: b !! positive second rate parameter
        real(dp), intent(in) :: c !! positive decay parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_genexpon_loglikelihood(data, a, b, c, loc, scale)
        status = 0
    end subroutine likelihood_genexpon_loglikelihood

    subroutine likelihood_genexpon_nnlf(data, a, b, c, loc, scale, value, status)
        !! Evaluate native genexpon negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! positive first rate parameter
        real(dp), intent(in) :: b !! positive second rate parameter
        real(dp), intent(in) :: c !! positive decay parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_genexpon_nnlf(data, a, b, c, loc, scale)
        status = 0
    end subroutine likelihood_genexpon_nnlf

    subroutine likelihood_skewnorm_loglikelihood(data, a, loc, scale, value, status)
        !! Evaluate native skewnorm log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! finite skewness parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_skewnorm_loglikelihood(data, a, loc, scale)
        status = 0
    end subroutine likelihood_skewnorm_loglikelihood

    subroutine likelihood_skewnorm_nnlf(data, a, loc, scale, value, status)
        !! Evaluate native skewnorm negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: a !! finite skewness parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_skewnorm_nnlf(data, a, loc, scale)
        status = 0
    end subroutine likelihood_skewnorm_nnlf

    subroutine likelihood_tukeylambda_loglikelihood(data, lam, loc, scale, value, status)
        !! Evaluate native tukeylambda log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: lam !! finite Tukey lambda shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_tukeylambda_loglikelihood(data, lam, loc, scale)
        status = 0
    end subroutine likelihood_tukeylambda_loglikelihood

    subroutine likelihood_tukeylambda_nnlf(data, lam, loc, scale, value, status)
        !! Evaluate native tukeylambda negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: lam !! finite Tukey lambda shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_tukeylambda_nnlf(data, lam, loc, scale)
        status = 0
    end subroutine likelihood_tukeylambda_nnlf

    subroutine likelihood_rice_loglikelihood(data, b, loc, scale, value, status)
        !! Evaluate native rice log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: b !! nonnegative finite Rice shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_rice_loglikelihood(data, b, loc, scale)
        status = 0
    end subroutine likelihood_rice_loglikelihood

    subroutine likelihood_rice_nnlf(data, b, loc, scale, value, status)
        !! Evaluate native rice negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: b !! nonnegative finite Rice shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_rice_nnlf(data, b, loc, scale)
        status = 0
    end subroutine likelihood_rice_nnlf

    subroutine likelihood_dpareto_lognorm_loglikelihood(data, u, s, a, b, loc, scale, value, status)
        !! Evaluate native dpareto_lognorm log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: u !! finite lognormal location shape parameter
        real(dp), intent(in) :: s !! positive lognormal scale shape parameter
        real(dp), intent(in) :: a !! positive upper-Pareto shape parameter
        real(dp), intent(in) :: b !! positive lower-Pareto shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive outer scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_dpareto_lognorm_loglikelihood(data, u, s, a, b, loc, scale)
        status = 0
    end subroutine likelihood_dpareto_lognorm_loglikelihood

    subroutine likelihood_dpareto_lognorm_nnlf(data, u, s, a, b, loc, scale, value, status)
        !! Evaluate native dpareto_lognorm negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: u !! finite lognormal location shape parameter
        real(dp), intent(in) :: s !! positive lognormal scale shape parameter
        real(dp), intent(in) :: a !! positive upper-Pareto shape parameter
        real(dp), intent(in) :: b !! positive lower-Pareto shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive outer scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_dpareto_lognorm_nnlf(data, u, s, a, b, loc, scale)
        status = 0
    end subroutine likelihood_dpareto_lognorm_nnlf

    subroutine likelihood_vonmises_loglikelihood(data, kappa, loc, scale, value, status)
        !! Evaluate native vonmises log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent angular observations
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! circular location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive angular scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_vonmises_loglikelihood(data, kappa, loc, scale)
        status = 0
    end subroutine likelihood_vonmises_loglikelihood

    subroutine likelihood_vonmises_nnlf(data, kappa, loc, scale, value, status)
        !! Evaluate native vonmises negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent angular observations
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! circular location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive angular scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_vonmises_nnlf(data, kappa, loc, scale)
        status = 0
    end subroutine likelihood_vonmises_nnlf

    subroutine likelihood_vonmises_line_loglikelihood(data, kappa, loc, scale, value, status)
        !! Evaluate native vonmises_line log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent bounded angular observations
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! support center required at this boundary
        real(dp), intent(in) :: scale !! positive angular scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_vonmises_line_loglikelihood(data, kappa, loc, scale)
        status = 0
    end subroutine likelihood_vonmises_line_loglikelihood

    subroutine likelihood_vonmises_line_nnlf(data, kappa, loc, scale, value, status)
        !! Evaluate native vonmises_line negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent bounded angular observations
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! support center required at this boundary
        real(dp), intent(in) :: scale !! positive angular scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_vonmises_line_nnlf(data, kappa, loc, scale)
        status = 0
    end subroutine likelihood_vonmises_line_nnlf

    subroutine likelihood_kstwobign_loglikelihood(data, loc, scale, value, status)
        !! Evaluate native kstwobign log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent positive observations
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_kstwobign_loglikelihood(data, loc, scale)
        status = 0
    end subroutine likelihood_kstwobign_loglikelihood

    subroutine likelihood_kstwobign_nnlf(data, loc, scale, value, status)
        !! Evaluate native kstwobign negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent positive observations
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_kstwobign_nnlf(data, loc, scale)
        status = 0
    end subroutine likelihood_kstwobign_nnlf

    subroutine likelihood_irwinhall_loglikelihood(data, n, loc, scale, value, status)
        !! Evaluate native irwinhall log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: n !! positive integer number of summed uniforms
        real(dp), intent(in) :: loc !! support location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_irwinhall_loglikelihood(data, n, loc, scale)
        status = 0
    end subroutine likelihood_irwinhall_loglikelihood

    subroutine likelihood_irwinhall_nnlf(data, n, loc, scale, value, status)
        !! Evaluate native irwinhall negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: n !! positive integer number of summed uniforms
        real(dp), intent(in) :: loc !! support location required at this boundary
        real(dp), intent(in) :: scale !! positive scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_irwinhall_nnlf(data, n, loc, scale)
        status = 0
    end subroutine likelihood_irwinhall_nnlf

    subroutine likelihood_ksone_loglikelihood(data, n, loc, scale, value, status)
        !! Evaluate native ksone log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: n !! positive integer sample size
        real(dp), intent(in) :: loc !! lower support location required at this boundary
        real(dp), intent(in) :: scale !! positive support scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_ksone_loglikelihood(data, n, loc, scale)
        status = 0
    end subroutine likelihood_ksone_loglikelihood

    subroutine likelihood_ksone_nnlf(data, n, loc, scale, value, status)
        !! Evaluate native ksone negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: n !! positive integer sample size
        real(dp), intent(in) :: loc !! lower support location required at this boundary
        real(dp), intent(in) :: scale !! positive support scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_ksone_nnlf(data, n, loc, scale)
        status = 0
    end subroutine likelihood_ksone_nnlf

    subroutine likelihood_kstwo_loglikelihood(data, n, loc, scale, value, status)
        !! Evaluate native kstwo log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent finite-sample two-sided KS observations
        real(dp), intent(in) :: n !! positive integer sample size
        real(dp), intent(in) :: loc !! lower support location required at this boundary
        real(dp), intent(in) :: scale !! positive support scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_kstwo_loglikelihood(data, n, loc, scale)
        status = 0
    end subroutine likelihood_kstwo_loglikelihood

    subroutine likelihood_kstwo_nnlf(data, n, loc, scale, value, status)
        !! Evaluate native kstwo negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent finite-sample two-sided KS observations
        real(dp), intent(in) :: n !! positive integer sample size
        real(dp), intent(in) :: loc !! lower support location required at this boundary
        real(dp), intent(in) :: scale !! positive support scale required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_kstwo_nnlf(data, n, loc, scale)
        status = 0
    end subroutine likelihood_kstwo_nnlf

    subroutine likelihood_levy_stable_loglikelihood(data, alpha, beta, loc, scale, value, status)
        !! Evaluate native levy_stable log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent Levy-stable observations
        real(dp), intent(in) :: alpha !! stability shape parameter in (0,2]
        real(dp), intent(in) :: beta !! skewness shape parameter in [-1,1]
        real(dp), intent(in) :: loc !! S1 location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_levy_stable_loglikelihood(data, alpha, beta, loc, scale)
        status = 0
    end subroutine likelihood_levy_stable_loglikelihood

    subroutine likelihood_levy_stable_nnlf(data, alpha, beta, loc, scale, value, status)
        !! Evaluate native levy_stable negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent Levy-stable observations
        real(dp), intent(in) :: alpha !! stability shape parameter in (0,2]
        real(dp), intent(in) :: beta !! skewness shape parameter in [-1,1]
        real(dp), intent(in) :: loc !! S1 location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_levy_stable_nnlf(data, alpha, beta, loc, scale)
        status = 0
    end subroutine likelihood_levy_stable_nnlf

    subroutine likelihood_studentized_range_loglikelihood(data, k, df, loc, scale, value, status)
        !! Evaluate native studentized_range log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent studentized-range observations
        real(dp), intent(in) :: k !! number-of-means shape parameter, > 1
        real(dp), intent(in) :: df !! degrees of freedom, > 0
        real(dp), intent(in) :: loc !! lower support location required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_studentized_range_loglikelihood(data, k, df, loc, scale)
        status = 0
    end subroutine likelihood_studentized_range_loglikelihood

    subroutine likelihood_studentized_range_nnlf(data, k, df, loc, scale, value, status)
        !! Evaluate native studentized_range negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent studentized-range observations
        real(dp), intent(in) :: k !! number-of-means shape parameter, > 1
        real(dp), intent(in) :: df !! degrees of freedom, > 0
        real(dp), intent(in) :: loc !! lower support location required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_studentized_range_nnlf(data, k, df, loc, scale)
        status = 0
    end subroutine likelihood_studentized_range_nnlf

    subroutine likelihood_ncx2_loglikelihood(data, df, nc, loc, scale, value, status)
        !! Evaluate native ncx2 log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: df !! positive degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_ncx2_loglikelihood(data, df, nc, loc, scale)
        status = 0
    end subroutine likelihood_ncx2_loglikelihood

    subroutine likelihood_ncx2_nnlf(data, df, nc, loc, scale, value, status)
        !! Evaluate native ncx2 negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: df !! positive degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_ncx2_nnlf(data, df, nc, loc, scale)
        status = 0
    end subroutine likelihood_ncx2_nnlf

    subroutine likelihood_ncf_loglikelihood(data, dfn, dfd, nc, loc, scale, value, status)
        !! Evaluate native ncf log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: dfn !! positive numerator degrees of freedom
        real(dp), intent(in) :: dfd !! positive denominator degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_ncf_loglikelihood(data, dfn, dfd, nc, loc, scale)
        status = 0
    end subroutine likelihood_ncf_loglikelihood

    subroutine likelihood_ncf_nnlf(data, dfn, dfd, nc, loc, scale, value, status)
        !! Evaluate native ncf negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: dfn !! positive numerator degrees of freedom
        real(dp), intent(in) :: dfd !! positive denominator degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_ncf_nnlf(data, dfn, dfd, nc, loc, scale)
        status = 0
    end subroutine likelihood_ncf_nnlf

    subroutine likelihood_geninvgauss_loglikelihood(data, p, b, loc, scale, value, status)
        !! Evaluate native geninvgauss log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: p !! real generalized-inverse-Gaussian shape
        real(dp), intent(in) :: b !! strictly positive generalized-inverse-Gaussian shape
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_geninvgauss_loglikelihood(data, p, b, loc, scale)
        status = 0
    end subroutine likelihood_geninvgauss_loglikelihood

    subroutine likelihood_geninvgauss_nnlf(data, p, b, loc, scale, value, status)
        !! Evaluate native geninvgauss negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: p !! real generalized-inverse-Gaussian shape
        real(dp), intent(in) :: b !! strictly positive generalized-inverse-Gaussian shape
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_geninvgauss_nnlf(data, p, b, loc, scale)
        status = 0
    end subroutine likelihood_geninvgauss_nnlf

    subroutine likelihood_norminvgauss_loglikelihood(data, a, b, loc, scale, value, status)
        !! Evaluate native norminvgauss log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: a !! positive normal-inverse-Gaussian tail shape
        real(dp), intent(in) :: b !! normal-inverse-Gaussian skew shape with abs(b) < a
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_norminvgauss_loglikelihood(data, a, b, loc, scale)
        status = 0
    end subroutine likelihood_norminvgauss_loglikelihood

    subroutine likelihood_norminvgauss_nnlf(data, a, b, loc, scale, value, status)
        !! Evaluate native norminvgauss negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: a !! positive normal-inverse-Gaussian tail shape
        real(dp), intent(in) :: b !! normal-inverse-Gaussian skew shape with abs(b) < a
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_norminvgauss_nnlf(data, a, b, loc, scale)
        status = 0
    end subroutine likelihood_norminvgauss_nnlf

    subroutine likelihood_genhyperbolic_loglikelihood(data, p, a, b, loc, scale, value, status)
        !! Evaluate native genhyperbolic log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: p !! real generalized-hyperbolic tail shape
        real(dp), intent(in) :: a !! positive generalized-hyperbolic shape
        real(dp), intent(in) :: b !! generalized-hyperbolic skew shape
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_genhyperbolic_loglikelihood(data, p, a, b, loc, scale)
        status = 0
    end subroutine likelihood_genhyperbolic_loglikelihood

    subroutine likelihood_genhyperbolic_nnlf(data, p, a, b, loc, scale, value, status)
        !! Evaluate native genhyperbolic negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: p !! real generalized-hyperbolic tail shape
        real(dp), intent(in) :: a !! positive generalized-hyperbolic shape
        real(dp), intent(in) :: b !! generalized-hyperbolic skew shape
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_genhyperbolic_nnlf(data, p, a, b, loc, scale)
        status = 0
    end subroutine likelihood_genhyperbolic_nnlf

    subroutine likelihood_nct_loglikelihood(data, df, nc, loc, scale, value, status)
        !! Evaluate native nct log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: df !! positive noncentral-t degrees of freedom
        real(dp), intent(in) :: nc !! finite noncentrality parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_nct_loglikelihood(data, df, nc, loc, scale)
        status = 0
    end subroutine likelihood_nct_loglikelihood

    subroutine likelihood_nct_nnlf(data, df, nc, loc, scale, value, status)
        !! Evaluate native nct negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: df !! positive noncentral-t degrees of freedom
        real(dp), intent(in) :: nc !! finite noncentrality parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_nct_nnlf(data, df, nc, loc, scale)
        status = 0
    end subroutine likelihood_nct_nnlf

    subroutine likelihood_gausshyper_loglikelihood(data, a, b, c, z, loc, scale, value, status)
        !! Evaluate native gausshyper log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: a !! positive first beta-shape parameter
        real(dp), intent(in) :: b !! positive second beta-shape parameter
        real(dp), intent(in) :: c !! finite hypergeometric tilt exponent
        real(dp), intent(in) :: z !! finite tilt parameter greater than -1
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_gausshyper_loglikelihood(data, a, b, c, z, loc, scale)
        status = 0
    end subroutine likelihood_gausshyper_loglikelihood

    subroutine likelihood_gausshyper_nnlf(data, a, b, c, z, loc, scale, value, status)
        !! Evaluate native gausshyper negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent observations
        real(dp), intent(in) :: a !! positive first beta-shape parameter
        real(dp), intent(in) :: b !! positive second beta-shape parameter
        real(dp), intent(in) :: c !! finite hypergeometric tilt exponent
        real(dp), intent(in) :: z !! finite tilt parameter greater than -1
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_gausshyper_nnlf(data, a, b, c, z, loc, scale)
        status = 0
    end subroutine likelihood_gausshyper_nnlf

    subroutine likelihood_landau_loglikelihood(data, loc, scale, value, status)
        !! Evaluate native landau log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_landau_loglikelihood(data, loc, scale)
        status = 0
    end subroutine likelihood_landau_loglikelihood

    subroutine likelihood_landau_nnlf(data, loc, scale, value, status)
        !! Evaluate native landau negative log likelihood without numerical reinterpretation.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty samples contribute zero even when numerical parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent real-valued observations
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_landau_nnlf(data, loc, scale)
        status = 0
    end subroutine likelihood_landau_nnlf
end module scifort_continuous_likelihood_bridge
