! SPDX-License-Identifier: MIT
program test_sampling_c_api
    use, intrinsic :: iso_c_binding, only : c_int, c_int64_t
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_random, only : rng_state, rng_seed, rng_get_state
    use scifort_random_variates, only : normal_rvs_array
    use scifort_random_variates, only : uniform_rvs_array
    use scifort_random_variates, only : exponential_rvs_array
    use scifort_random_variates, only : laplace_rvs_array
    use scifort_random_variates, only : logistic_rvs_array
    use scifort_random_variates, only : cauchy_rvs_array
    use scifort_random_variates, only : rayleigh_rvs_array
    use scifort_random_variates, only : gamma_rvs_array
    use scifort_random_variates, only : chi2_rvs_array
    use scifort_random_variates, only : t_rvs_array
    use scifort_random_variates, only : lognormal_rvs_array
    use scifort_random_variates, only : weibull_rvs_array
    use scifort_random_variates, only : pareto_rvs_array
    use scifort_random_variates, only : beta_rvs_array
    use scifort_random_variates, only : f_rvs_array
    use scifort_random_variates, only : gumbel_r_rvs_array
    use scifort_random_variates, only : gumbel_l_rvs_array
    use scifort_random_variates, only : powerlaw_rvs_array
    use scifort_random_variates, only : triang_rvs_array
    use scifort_random_variates, only : genpareto_rvs_array
    use scifort_random_variates, only : arcsine_rvs_array
    use scifort_random_variates, only : halfnorm_rvs_array
    use scifort_random_variates, only : halfcauchy_rvs_array
    use scifort_random_variates, only : lomax_rvs_array
    use scifort_random_variates, only : chi_rvs_array
    use scifort_random_variates, only : maxwell_rvs_array
    use scifort_random_variates, only : cosine_rvs_array
    use scifort_random_variates, only : semicircular_rvs_array
    use scifort_random_variates, only : anglit_rvs_array
    use scifort_random_variates, only : moyal_rvs_array
    use scifort_random_variates, only : bernoulli_rvs_array
    use scifort_random_variates, only : poisson_rvs_array
    use scifort_random_variates, only : geometric_rvs_array
    use scifort_random_variates, only : binomial_rvs_array
    use scifort_random_variates, only : negative_binomial_rvs_array
    use scifort_random_variates, only : hypsecant_rvs_array
    use scifort_random_variates, only : halflogistic_rvs_array
    use scifort_random_variates, only : invgamma_rvs_array
    use scifort_random_variates, only : invgauss_rvs_array
    use scifort_random_variates, only : levy_rvs_array
    use scifort_random_variates, only : loglaplace_rvs_array
    use scifort_random_variates, only : bradford_rvs_array
    use scifort_random_variates, only : truncexpon_rvs_array
    use scifort_random_variates, only : fisk_rvs_array
    use scifort_random_variates, only : dweibull_rvs_array
    use scifort_random_variates, only : alpha_rvs_array
    use scifort_random_variates, only : fatiguelife_rvs_array
    use scifort_random_variates, only : genlogistic_rvs_array
    use scifort_random_variates, only : gennorm_rvs_array
    use scifort_random_variates, only : nakagami_rvs_array
    use scifort_random_variates, only : powernorm_rvs_array
    use scifort_random_variates, only : loggamma_rvs_array
    use scifort_random_variates, only : wald_rvs_array
    use scifort_random_variates, only : gompertz_rvs_array
    use scifort_random_variates, only : invweibull_rvs_array
    use scifort_random_variates, only : betaprime_rvs_array
    use scifort_random_variates, only : burr12_rvs_array
    use scifort_random_variates, only : genhalflogistic_rvs_array
    use scifort_random_variates, only : exponpow_rvs_array
    use scifort_random_variates, only : exponweib_rvs_array
    use scifort_random_variates, only : powerlognorm_rvs_array
    use scifort_random_variates, only : levy_l_rvs_array
    use scifort_random_variates, only : weibull_max_rvs_array
    use scifort_random_variates, only : rdist_rvs_array
    use scifort_random_variates, only : skewcauchy_rvs_array
    use scifort_random_variates, only : dgamma_rvs_array
    use scifort_random_variates, only : laplace_asymmetric_rvs_array
    use scifort_random_variates, only : truncnorm_rvs_array
    use scifort_random_variates, only : loguniform_rvs_array
    use scifort_random_variates, only : foldnorm_rvs_array
    use scifort_random_variates, only : foldcauchy_rvs_array
    use scifort_random_variates, only : recipinvgauss_rvs_array
    use scifort_random_variates, only : truncpareto_rvs_array
    use scifort_random_variates, only : exponnorm_rvs_array
    use scifort_random_variates, only : johnsonsb_rvs_array
    use scifort_random_variates, only : johnsonsu_rvs_array
    use scifort_random_variates, only : trapezoid_rvs_array
    use scifort_random_variates, only : burr_rvs_array
    use scifort_random_variates, only : mielke_rvs_array
    use scifort_random_variates, only : gibrat_rvs_array
    use scifort_random_variates, only : wrapcauchy_rvs_array
    use scifort_random_variates, only : genextreme_rvs_array
    use scifort_random_variates, only : kappa3_rvs_array
    use scifort_random_variates, only : kappa4_rvs_array
    use scifort_random_variates, only : truncweibull_min_rvs_array
    use scifort_random_variates, only : gengamma_rvs_array
    use scifort_random_variates, only : halfgennorm_rvs_array
    use scifort_random_variates, only : argus_rvs_array
    use scifort_random_variates, only : erlang_rvs_array
    use scifort_random_variates, only : crystalball_rvs_array
    use scifort_random_variates, only : jf_skew_t_rvs_array
    use scifort_random_variates, only : pearson3_rvs_array
    use scifort_random_variates, only : rel_breitwigner_rvs_array
    use scifort_random_variates, only : genexpon_rvs_array
    use scifort_random_variates, only : skewnorm_rvs_array
    use scifort_random_variates, only : tukeylambda_rvs_array
    use scifort_random_variates, only : rice_rvs_array
    use scifort_random_variates, only : dpareto_lognorm_rvs_array
    use scifort_random_variates, only : vonmises_rvs_array
    use scifort_random_variates, only : vonmises_line_rvs_array
    use scifort_random_variates, only : kstwobign_rvs_array
    use scifort_random_variates, only : irwinhall_rvs_array
    use scifort_random_variates, only : ksone_rvs_array
    use scifort_random_variates, only : kstwo_rvs_array
    use scifort_random_variates, only : ncx2_rvs_array
    use scifort_random_variates, only : ncf_rvs_array
    use scifort_random_variates, only : randint_rvs_array
    use scifort_random_variates, only : planck_rvs_array
    use scifort_random_variates, only : dlaplace_rvs_array
    use scifort_random_variates, only : logser_rvs_array
    use scifort_random_variates, only : betabinom_rvs_array
    use scifort_random_variates, only : hypergeom_rvs_array
    use scifort_random_variates, only : nhypergeom_rvs_array
    use scifort_random_variates, only : boltzmann_rvs_array
    use scifort_random_variates, only : betanbinom_rvs_array
    use scifort_random_variates, only : yulesimon_rvs_array
    use scifort_random_variates, only : zipf_rvs_array
    use scifort_random_variates, only : zipfian_rvs_array
    use scifort_random_variates, only : geninvgauss_rvs_array
    use scifort_random_variates, only : norminvgauss_rvs_array
    use scifort_random_variates, only : skellam_rvs_array
    use scifort_random_variates, only : genhyperbolic_rvs_array
    use scifort_random_variates, only : nchypergeom_fisher_rvs_array
    use scifort_random_variates, only : nct_rvs_array
    use scifort_random_variates, only : gausshyper_rvs_array
    use scifort_random_variates, only : landau_rvs_array
    use scifort_random_variates, only : nchypergeom_wallenius_rvs_array
    use scifort_random_variates, only : poisson_binom_rvs_array
    use scifort_random_variates, only : levy_stable_rvs_array
    use scifort_random_variates, only : studentized_range_rvs_array
    use scifort_c_api_generated_sampling, only : scifort_normal_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_uniform_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_exponential_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_laplace_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_logistic_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_cauchy_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_rayleigh_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_gamma_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_chi2_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_t_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_lognormal_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_weibull_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_pareto_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_beta_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_f_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_gumbel_r_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_gumbel_l_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_powerlaw_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_triang_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_genpareto_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_arcsine_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_halfnorm_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_halfcauchy_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_lomax_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_chi_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_maxwell_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_cosine_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_semicircular_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_anglit_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_moyal_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_bernoulli_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_poisson_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_geometric_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_binomial_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_negative_binomial_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_hypsecant_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_halflogistic_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_invgamma_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_invgauss_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_levy_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_loglaplace_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_bradford_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_truncexpon_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_fisk_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_dweibull_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_alpha_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_fatiguelife_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_genlogistic_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_gennorm_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_nakagami_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_powernorm_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_loggamma_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_wald_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_gompertz_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_invweibull_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_betaprime_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_burr12_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_genhalflogistic_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_exponpow_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_exponweib_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_powerlognorm_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_levy_l_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_weibull_max_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_rdist_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_skewcauchy_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_dgamma_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_laplace_asymmetric_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_truncnorm_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_loguniform_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_foldnorm_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_foldcauchy_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_recipinvgauss_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_truncpareto_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_exponnorm_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_johnsonsb_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_johnsonsu_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_trapezoid_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_burr_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_mielke_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_gibrat_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_wrapcauchy_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_genextreme_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_kappa3_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_kappa4_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_truncweibull_min_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_gengamma_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_halfgennorm_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_argus_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_erlang_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_crystalball_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_jf_skew_t_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_pearson3_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_rel_breitwigner_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_genexpon_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_skewnorm_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_tukeylambda_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_rice_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_dpareto_lognorm_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_vonmises_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_vonmises_line_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_kstwobign_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_irwinhall_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_ksone_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_kstwo_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_ncx2_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_ncf_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_randint_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_planck_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_dlaplace_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_logser_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_betabinom_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_hypergeom_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_nhypergeom_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_boltzmann_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_betanbinom_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_yulesimon_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_zipf_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_zipfian_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_geninvgauss_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_norminvgauss_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_skellam_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_genhyperbolic_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_nchypergeom_fisher_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_nct_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_gausshyper_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_landau_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_nchypergeom_wallenius_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_poisson_binom_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_levy_stable_rvs_array_f64
    use scifort_c_api_generated_sampling, only : scifort_studentized_range_rvs_array_f64
    implicit none
    type(rng_state) :: state
    integer(c_int64_t) :: encoded(6), expected(6)
    integer(c_int) :: status
    integer :: cases = 0
    real(dp) :: native(2), foreign(2)

    ! normal: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call normal_rvs_array(state, native(:2), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_normal_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('normal ordinary')
    ! normal: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call normal_rvs_array(state, native(:0), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_normal_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('normal empty')
    ! normal: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call normal_rvs_array(state, native(:2), &
        0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_normal_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, -1.0_dp, status)
    call compare('normal invalid')
    ! uniform: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call uniform_rvs_array(state, native(:2), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_uniform_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('uniform ordinary')
    ! uniform: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call uniform_rvs_array(state, native(:0), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_uniform_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('uniform empty')
    ! uniform: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call uniform_rvs_array(state, native(:2), &
        0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_uniform_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, -1.0_dp, status)
    call compare('uniform invalid')
    ! exponential: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call exponential_rvs_array(state, native(:2), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_exponential_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('exponential ordinary')
    ! exponential: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call exponential_rvs_array(state, native(:0), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_exponential_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('exponential empty')
    ! exponential: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call exponential_rvs_array(state, native(:2), &
        0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_exponential_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, -1.0_dp, status)
    call compare('exponential invalid')
    ! laplace: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call laplace_rvs_array(state, native(:2), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_laplace_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('laplace ordinary')
    ! laplace: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call laplace_rvs_array(state, native(:0), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_laplace_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('laplace empty')
    ! laplace: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call laplace_rvs_array(state, native(:2), &
        0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_laplace_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, -1.0_dp, status)
    call compare('laplace invalid')
    ! logistic: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call logistic_rvs_array(state, native(:2), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_logistic_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('logistic ordinary')
    ! logistic: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call logistic_rvs_array(state, native(:0), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_logistic_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('logistic empty')
    ! logistic: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call logistic_rvs_array(state, native(:2), &
        0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_logistic_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, -1.0_dp, status)
    call compare('logistic invalid')
    ! cauchy: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call cauchy_rvs_array(state, native(:2), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_cauchy_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('cauchy ordinary')
    ! cauchy: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call cauchy_rvs_array(state, native(:0), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_cauchy_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('cauchy empty')
    ! cauchy: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call cauchy_rvs_array(state, native(:2), &
        0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_cauchy_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, -1.0_dp, status)
    call compare('cauchy invalid')
    ! rayleigh: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call rayleigh_rvs_array(state, native(:2), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_rayleigh_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('rayleigh ordinary')
    ! rayleigh: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call rayleigh_rvs_array(state, native(:0), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_rayleigh_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('rayleigh empty')
    ! rayleigh: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call rayleigh_rvs_array(state, native(:2), &
        0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_rayleigh_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, -1.0_dp, status)
    call compare('rayleigh invalid')
    ! gamma: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call gamma_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_gamma_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('gamma ordinary')
    ! gamma: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call gamma_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_gamma_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('gamma empty')
    ! gamma: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call gamma_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_gamma_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('gamma invalid')
    ! chi2: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call chi2_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_chi2_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('chi2 ordinary')
    ! chi2: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call chi2_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_chi2_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('chi2 empty')
    ! chi2: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call chi2_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_chi2_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('chi2 invalid')
    ! t: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call t_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_t_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('t ordinary')
    ! t: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call t_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_t_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('t empty')
    ! t: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call t_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_t_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('t invalid')
    ! lognormal: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call lognormal_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_lognormal_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('lognormal ordinary')
    ! lognormal: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call lognormal_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_lognormal_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('lognormal empty')
    ! lognormal: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call lognormal_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_lognormal_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('lognormal invalid')
    ! weibull: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call weibull_rvs_array(state, native(:2), &
        1.5_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_weibull_rvs_array_f64(2_c_int, encoded, foreign, &
        1.5_dp, 0.0_dp, 1.0_dp, status)
    call compare('weibull ordinary')
    ! weibull: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call weibull_rvs_array(state, native(:0), &
        1.5_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_weibull_rvs_array_f64(0_c_int, encoded, foreign, &
        1.5_dp, 0.0_dp, 1.0_dp, status)
    call compare('weibull empty')
    ! weibull: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call weibull_rvs_array(state, native(:2), &
        1.5_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_weibull_rvs_array_f64(2_c_int, encoded, foreign, &
        1.5_dp, 0.0_dp, -1.0_dp, status)
    call compare('weibull invalid')
    ! pareto: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call pareto_rvs_array(state, native(:2), &
        2.0_dp, -1.0_dp, 0.5_dp)
    call rng_get_state(state, expected)
    call scifort_pareto_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, -1.0_dp, 0.5_dp, status)
    call compare('pareto ordinary')
    ! pareto: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call pareto_rvs_array(state, native(:0), &
        2.0_dp, -1.0_dp, 0.5_dp)
    call rng_get_state(state, expected)
    call scifort_pareto_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, -1.0_dp, 0.5_dp, status)
    call compare('pareto empty')
    ! pareto: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call pareto_rvs_array(state, native(:2), &
        2.0_dp, -1.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_pareto_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, -1.0_dp, -1.0_dp, status)
    call compare('pareto invalid')
    ! beta: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call beta_rvs_array(state, native(:2), &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_beta_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('beta ordinary')
    ! beta: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call beta_rvs_array(state, native(:0), &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_beta_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('beta empty')
    ! beta: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call beta_rvs_array(state, native(:2), &
        2.0_dp, 3.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_beta_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('beta invalid')
    ! f: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call f_rvs_array(state, native(:2), &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_f_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('f ordinary')
    ! f: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call f_rvs_array(state, native(:0), &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_f_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('f empty')
    ! f: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call f_rvs_array(state, native(:2), &
        2.0_dp, 3.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_f_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('f invalid')
    ! gumbel_r: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call gumbel_r_rvs_array(state, native(:2), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_gumbel_r_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('gumbel_r ordinary')
    ! gumbel_r: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call gumbel_r_rvs_array(state, native(:0), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_gumbel_r_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('gumbel_r empty')
    ! gumbel_r: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call gumbel_r_rvs_array(state, native(:2), &
        0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_gumbel_r_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, -1.0_dp, status)
    call compare('gumbel_r invalid')
    ! gumbel_l: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call gumbel_l_rvs_array(state, native(:2), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_gumbel_l_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('gumbel_l ordinary')
    ! gumbel_l: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call gumbel_l_rvs_array(state, native(:0), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_gumbel_l_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('gumbel_l empty')
    ! gumbel_l: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call gumbel_l_rvs_array(state, native(:2), &
        0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_gumbel_l_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, -1.0_dp, status)
    call compare('gumbel_l invalid')
    ! powerlaw: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call powerlaw_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_powerlaw_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('powerlaw ordinary')
    ! powerlaw: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call powerlaw_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_powerlaw_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('powerlaw empty')
    ! powerlaw: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call powerlaw_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_powerlaw_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('powerlaw invalid')
    ! triang: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call triang_rvs_array(state, native(:2), &
        0.4_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_triang_rvs_array_f64(2_c_int, encoded, foreign, &
        0.4_dp, 0.0_dp, 1.0_dp, status)
    call compare('triang ordinary')
    ! triang: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call triang_rvs_array(state, native(:0), &
        0.4_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_triang_rvs_array_f64(0_c_int, encoded, foreign, &
        0.4_dp, 0.0_dp, 1.0_dp, status)
    call compare('triang empty')
    ! triang: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call triang_rvs_array(state, native(:2), &
        0.4_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_triang_rvs_array_f64(2_c_int, encoded, foreign, &
        0.4_dp, 0.0_dp, -1.0_dp, status)
    call compare('triang invalid')
    ! genpareto: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call genpareto_rvs_array(state, native(:2), &
        0.3_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_genpareto_rvs_array_f64(2_c_int, encoded, foreign, &
        0.3_dp, 0.0_dp, 1.0_dp, status)
    call compare('genpareto ordinary')
    ! genpareto: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call genpareto_rvs_array(state, native(:0), &
        0.3_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_genpareto_rvs_array_f64(0_c_int, encoded, foreign, &
        0.3_dp, 0.0_dp, 1.0_dp, status)
    call compare('genpareto empty')
    ! genpareto: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call genpareto_rvs_array(state, native(:2), &
        0.3_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_genpareto_rvs_array_f64(2_c_int, encoded, foreign, &
        0.3_dp, 0.0_dp, -1.0_dp, status)
    call compare('genpareto invalid')
    ! arcsine: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call arcsine_rvs_array(state, native(:2), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_arcsine_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('arcsine ordinary')
    ! arcsine: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call arcsine_rvs_array(state, native(:0), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_arcsine_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('arcsine empty')
    ! arcsine: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call arcsine_rvs_array(state, native(:2), &
        0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_arcsine_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, -1.0_dp, status)
    call compare('arcsine invalid')
    ! halfnorm: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call halfnorm_rvs_array(state, native(:2), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_halfnorm_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('halfnorm ordinary')
    ! halfnorm: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call halfnorm_rvs_array(state, native(:0), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_halfnorm_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('halfnorm empty')
    ! halfnorm: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call halfnorm_rvs_array(state, native(:2), &
        0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_halfnorm_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, -1.0_dp, status)
    call compare('halfnorm invalid')
    ! halfcauchy: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call halfcauchy_rvs_array(state, native(:2), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_halfcauchy_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('halfcauchy ordinary')
    ! halfcauchy: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call halfcauchy_rvs_array(state, native(:0), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_halfcauchy_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('halfcauchy empty')
    ! halfcauchy: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call halfcauchy_rvs_array(state, native(:2), &
        0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_halfcauchy_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, -1.0_dp, status)
    call compare('halfcauchy invalid')
    ! lomax: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call lomax_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_lomax_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('lomax ordinary')
    ! lomax: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call lomax_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_lomax_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('lomax empty')
    ! lomax: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call lomax_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_lomax_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('lomax invalid')
    ! chi: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call chi_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_chi_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('chi ordinary')
    ! chi: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call chi_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_chi_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('chi empty')
    ! chi: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call chi_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_chi_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('chi invalid')
    ! maxwell: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call maxwell_rvs_array(state, native(:2), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_maxwell_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('maxwell ordinary')
    ! maxwell: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call maxwell_rvs_array(state, native(:0), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_maxwell_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('maxwell empty')
    ! maxwell: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call maxwell_rvs_array(state, native(:2), &
        0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_maxwell_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, -1.0_dp, status)
    call compare('maxwell invalid')
    ! cosine: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call cosine_rvs_array(state, native(:2), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_cosine_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('cosine ordinary')
    ! cosine: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call cosine_rvs_array(state, native(:0), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_cosine_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('cosine empty')
    ! cosine: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call cosine_rvs_array(state, native(:2), &
        0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_cosine_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, -1.0_dp, status)
    call compare('cosine invalid')
    ! semicircular: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call semicircular_rvs_array(state, native(:2), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_semicircular_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('semicircular ordinary')
    ! semicircular: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call semicircular_rvs_array(state, native(:0), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_semicircular_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('semicircular empty')
    ! semicircular: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call semicircular_rvs_array(state, native(:2), &
        0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_semicircular_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, -1.0_dp, status)
    call compare('semicircular invalid')
    ! anglit: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call anglit_rvs_array(state, native(:2), &
        0.0_dp, 2.0_dp)
    call rng_get_state(state, expected)
    call scifort_anglit_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 2.0_dp, status)
    call compare('anglit ordinary')
    ! anglit: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call anglit_rvs_array(state, native(:0), &
        0.0_dp, 2.0_dp)
    call rng_get_state(state, expected)
    call scifort_anglit_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 2.0_dp, status)
    call compare('anglit empty')
    ! anglit: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call anglit_rvs_array(state, native(:2), &
        0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_anglit_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, -1.0_dp, status)
    call compare('anglit invalid')
    ! moyal: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call moyal_rvs_array(state, native(:2), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_moyal_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('moyal ordinary')
    ! moyal: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call moyal_rvs_array(state, native(:0), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_moyal_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('moyal empty')
    ! moyal: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call moyal_rvs_array(state, native(:2), &
        0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_moyal_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, -1.0_dp, status)
    call compare('moyal invalid')
    ! bernoulli: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call bernoulli_rvs_array(state, native(:2), &
        0.4_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_bernoulli_rvs_array_f64(2_c_int, encoded, foreign, &
        0.4_dp, 0.0_dp, status)
    call compare('bernoulli ordinary')
    ! bernoulli: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call bernoulli_rvs_array(state, native(:0), &
        0.4_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_bernoulli_rvs_array_f64(0_c_int, encoded, foreign, &
        0.4_dp, 0.0_dp, status)
    call compare('bernoulli empty')
    ! bernoulli: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call bernoulli_rvs_array(state, native(:2), &
        -1.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_bernoulli_rvs_array_f64(2_c_int, encoded, foreign, &
        -1.0_dp, 0.0_dp, status)
    call compare('bernoulli invalid')
    ! poisson: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call poisson_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_poisson_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, status)
    call compare('poisson ordinary')
    ! poisson: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call poisson_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_poisson_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, status)
    call compare('poisson empty')
    ! poisson: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call poisson_rvs_array(state, native(:2), &
        -1.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_poisson_rvs_array_f64(2_c_int, encoded, foreign, &
        -1.0_dp, 0.0_dp, status)
    call compare('poisson invalid')
    ! geometric: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call geometric_rvs_array(state, native(:2), &
        0.4_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_geometric_rvs_array_f64(2_c_int, encoded, foreign, &
        0.4_dp, 0.0_dp, status)
    call compare('geometric ordinary')
    ! geometric: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call geometric_rvs_array(state, native(:0), &
        0.4_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_geometric_rvs_array_f64(0_c_int, encoded, foreign, &
        0.4_dp, 0.0_dp, status)
    call compare('geometric empty')
    ! geometric: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call geometric_rvs_array(state, native(:2), &
        -1.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_geometric_rvs_array_f64(2_c_int, encoded, foreign, &
        -1.0_dp, 0.0_dp, status)
    call compare('geometric invalid')
    ! binomial: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call binomial_rvs_array(state, native(:2), &
        5.0_dp, 0.4_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_binomial_rvs_array_f64(2_c_int, encoded, foreign, &
        5.0_dp, 0.4_dp, 0.0_dp, status)
    call compare('binomial ordinary')
    ! binomial: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call binomial_rvs_array(state, native(:0), &
        5.0_dp, 0.4_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_binomial_rvs_array_f64(0_c_int, encoded, foreign, &
        5.0_dp, 0.4_dp, 0.0_dp, status)
    call compare('binomial empty')
    ! binomial: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call binomial_rvs_array(state, native(:2), &
        -1.0_dp, 0.4_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_binomial_rvs_array_f64(2_c_int, encoded, foreign, &
        -1.0_dp, 0.4_dp, 0.0_dp, status)
    call compare('binomial invalid')
    ! negative_binomial: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call negative_binomial_rvs_array(state, native(:2), &
        3.0_dp, 0.4_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_negative_binomial_rvs_array_f64(2_c_int, encoded, foreign, &
        3.0_dp, 0.4_dp, 0.0_dp, status)
    call compare('negative_binomial ordinary')
    ! negative_binomial: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call negative_binomial_rvs_array(state, native(:0), &
        3.0_dp, 0.4_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_negative_binomial_rvs_array_f64(0_c_int, encoded, foreign, &
        3.0_dp, 0.4_dp, 0.0_dp, status)
    call compare('negative_binomial empty')
    ! negative_binomial: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call negative_binomial_rvs_array(state, native(:2), &
        -1.0_dp, 0.4_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_negative_binomial_rvs_array_f64(2_c_int, encoded, foreign, &
        -1.0_dp, 0.4_dp, 0.0_dp, status)
    call compare('negative_binomial invalid')
    ! hypsecant: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call hypsecant_rvs_array(state, native(:2), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_hypsecant_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('hypsecant ordinary')
    ! hypsecant: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call hypsecant_rvs_array(state, native(:0), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_hypsecant_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('hypsecant empty')
    ! hypsecant: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call hypsecant_rvs_array(state, native(:2), &
        0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_hypsecant_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, -1.0_dp, status)
    call compare('hypsecant invalid')
    ! halflogistic: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call halflogistic_rvs_array(state, native(:2), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_halflogistic_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('halflogistic ordinary')
    ! halflogistic: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call halflogistic_rvs_array(state, native(:0), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_halflogistic_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('halflogistic empty')
    ! halflogistic: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call halflogistic_rvs_array(state, native(:2), &
        0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_halflogistic_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, -1.0_dp, status)
    call compare('halflogistic invalid')
    ! invgamma: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call invgamma_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_invgamma_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('invgamma ordinary')
    ! invgamma: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call invgamma_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_invgamma_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('invgamma empty')
    ! invgamma: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call invgamma_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_invgamma_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('invgamma invalid')
    ! invgauss: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call invgauss_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_invgauss_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('invgauss ordinary')
    ! invgauss: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call invgauss_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_invgauss_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('invgauss empty')
    ! invgauss: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call invgauss_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_invgauss_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('invgauss invalid')
    ! levy: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call levy_rvs_array(state, native(:2), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_levy_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('levy ordinary')
    ! levy: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call levy_rvs_array(state, native(:0), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_levy_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('levy empty')
    ! levy: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call levy_rvs_array(state, native(:2), &
        0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_levy_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, -1.0_dp, status)
    call compare('levy invalid')
    ! loglaplace: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call loglaplace_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_loglaplace_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('loglaplace ordinary')
    ! loglaplace: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call loglaplace_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_loglaplace_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('loglaplace empty')
    ! loglaplace: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call loglaplace_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_loglaplace_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('loglaplace invalid')
    ! bradford: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call bradford_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_bradford_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('bradford ordinary')
    ! bradford: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call bradford_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_bradford_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('bradford empty')
    ! bradford: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call bradford_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_bradford_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('bradford invalid')
    ! truncexpon: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call truncexpon_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_truncexpon_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('truncexpon ordinary')
    ! truncexpon: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call truncexpon_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_truncexpon_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('truncexpon empty')
    ! truncexpon: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call truncexpon_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_truncexpon_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('truncexpon invalid')
    ! fisk: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call fisk_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_fisk_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('fisk ordinary')
    ! fisk: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call fisk_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_fisk_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('fisk empty')
    ! fisk: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call fisk_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_fisk_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('fisk invalid')
    ! dweibull: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call dweibull_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_dweibull_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('dweibull ordinary')
    ! dweibull: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call dweibull_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_dweibull_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('dweibull empty')
    ! dweibull: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call dweibull_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_dweibull_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('dweibull invalid')
    ! alpha: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call alpha_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_alpha_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('alpha ordinary')
    ! alpha: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call alpha_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_alpha_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('alpha empty')
    ! alpha: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call alpha_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_alpha_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('alpha invalid')
    ! fatiguelife: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call fatiguelife_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_fatiguelife_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('fatiguelife ordinary')
    ! fatiguelife: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call fatiguelife_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_fatiguelife_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('fatiguelife empty')
    ! fatiguelife: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call fatiguelife_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_fatiguelife_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('fatiguelife invalid')
    ! genlogistic: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call genlogistic_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_genlogistic_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('genlogistic ordinary')
    ! genlogistic: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call genlogistic_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_genlogistic_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('genlogistic empty')
    ! genlogistic: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call genlogistic_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_genlogistic_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('genlogistic invalid')
    ! gennorm: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call gennorm_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_gennorm_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('gennorm ordinary')
    ! gennorm: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call gennorm_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_gennorm_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('gennorm empty')
    ! gennorm: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call gennorm_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_gennorm_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('gennorm invalid')
    ! nakagami: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call nakagami_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_nakagami_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('nakagami ordinary')
    ! nakagami: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call nakagami_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_nakagami_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('nakagami empty')
    ! nakagami: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call nakagami_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_nakagami_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('nakagami invalid')
    ! powernorm: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call powernorm_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_powernorm_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('powernorm ordinary')
    ! powernorm: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call powernorm_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_powernorm_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('powernorm empty')
    ! powernorm: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call powernorm_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_powernorm_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('powernorm invalid')
    ! loggamma: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call loggamma_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_loggamma_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('loggamma ordinary')
    ! loggamma: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call loggamma_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_loggamma_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('loggamma empty')
    ! loggamma: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call loggamma_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_loggamma_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('loggamma invalid')
    ! wald: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call wald_rvs_array(state, native(:2), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_wald_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('wald ordinary')
    ! wald: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call wald_rvs_array(state, native(:0), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_wald_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('wald empty')
    ! wald: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call wald_rvs_array(state, native(:2), &
        0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_wald_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, -1.0_dp, status)
    call compare('wald invalid')
    ! gompertz: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call gompertz_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_gompertz_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('gompertz ordinary')
    ! gompertz: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call gompertz_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_gompertz_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('gompertz empty')
    ! gompertz: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call gompertz_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_gompertz_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('gompertz invalid')
    ! invweibull: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call invweibull_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_invweibull_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('invweibull ordinary')
    ! invweibull: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call invweibull_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_invweibull_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('invweibull empty')
    ! invweibull: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call invweibull_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_invweibull_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('invweibull invalid')
    ! betaprime: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call betaprime_rvs_array(state, native(:2), &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_betaprime_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('betaprime ordinary')
    ! betaprime: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call betaprime_rvs_array(state, native(:0), &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_betaprime_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('betaprime empty')
    ! betaprime: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call betaprime_rvs_array(state, native(:2), &
        2.0_dp, 3.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_betaprime_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('betaprime invalid')
    ! burr12: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call burr12_rvs_array(state, native(:2), &
        1.5_dp, 2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_burr12_rvs_array_f64(2_c_int, encoded, foreign, &
        1.5_dp, 2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('burr12 ordinary')
    ! burr12: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call burr12_rvs_array(state, native(:0), &
        1.5_dp, 2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_burr12_rvs_array_f64(0_c_int, encoded, foreign, &
        1.5_dp, 2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('burr12 empty')
    ! burr12: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call burr12_rvs_array(state, native(:2), &
        1.5_dp, 2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_burr12_rvs_array_f64(2_c_int, encoded, foreign, &
        1.5_dp, 2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('burr12 invalid')
    ! genhalflogistic: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call genhalflogistic_rvs_array(state, native(:2), &
        0.5_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_genhalflogistic_rvs_array_f64(2_c_int, encoded, foreign, &
        0.5_dp, 0.0_dp, 1.0_dp, status)
    call compare('genhalflogistic ordinary')
    ! genhalflogistic: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call genhalflogistic_rvs_array(state, native(:0), &
        0.5_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_genhalflogistic_rvs_array_f64(0_c_int, encoded, foreign, &
        0.5_dp, 0.0_dp, 1.0_dp, status)
    call compare('genhalflogistic empty')
    ! genhalflogistic: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call genhalflogistic_rvs_array(state, native(:2), &
        0.5_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_genhalflogistic_rvs_array_f64(2_c_int, encoded, foreign, &
        0.5_dp, 0.0_dp, -1.0_dp, status)
    call compare('genhalflogistic invalid')
    ! exponpow: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call exponpow_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_exponpow_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('exponpow ordinary')
    ! exponpow: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call exponpow_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_exponpow_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('exponpow empty')
    ! exponpow: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call exponpow_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_exponpow_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('exponpow invalid')
    ! exponweib: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call exponweib_rvs_array(state, native(:2), &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_exponweib_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('exponweib ordinary')
    ! exponweib: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call exponweib_rvs_array(state, native(:0), &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_exponweib_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('exponweib empty')
    ! exponweib: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call exponweib_rvs_array(state, native(:2), &
        2.0_dp, 3.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_exponweib_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('exponweib invalid')
    ! powerlognorm: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call powerlognorm_rvs_array(state, native(:2), &
        2.0_dp, 1.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_powerlognorm_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('powerlognorm ordinary')
    ! powerlognorm: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call powerlognorm_rvs_array(state, native(:0), &
        2.0_dp, 1.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_powerlognorm_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('powerlognorm empty')
    ! powerlognorm: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call powerlognorm_rvs_array(state, native(:2), &
        2.0_dp, 1.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_powerlognorm_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 1.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('powerlognorm invalid')
    ! levy_l: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call levy_l_rvs_array(state, native(:2), &
        1.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_levy_l_rvs_array_f64(2_c_int, encoded, foreign, &
        1.0_dp, 1.0_dp, status)
    call compare('levy_l ordinary')
    ! levy_l: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call levy_l_rvs_array(state, native(:0), &
        1.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_levy_l_rvs_array_f64(0_c_int, encoded, foreign, &
        1.0_dp, 1.0_dp, status)
    call compare('levy_l empty')
    ! levy_l: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call levy_l_rvs_array(state, native(:2), &
        1.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_levy_l_rvs_array_f64(2_c_int, encoded, foreign, &
        1.0_dp, -1.0_dp, status)
    call compare('levy_l invalid')
    ! weibull_max: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call weibull_max_rvs_array(state, native(:2), &
        2.0_dp, 1.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_weibull_max_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 1.0_dp, 1.0_dp, status)
    call compare('weibull_max ordinary')
    ! weibull_max: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call weibull_max_rvs_array(state, native(:0), &
        2.0_dp, 1.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_weibull_max_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 1.0_dp, 1.0_dp, status)
    call compare('weibull_max empty')
    ! weibull_max: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call weibull_max_rvs_array(state, native(:2), &
        2.0_dp, 1.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_weibull_max_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 1.0_dp, -1.0_dp, status)
    call compare('weibull_max invalid')
    ! rdist: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call rdist_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_rdist_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('rdist ordinary')
    ! rdist: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call rdist_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_rdist_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('rdist empty')
    ! rdist: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call rdist_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_rdist_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('rdist invalid')
    ! skewcauchy: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call skewcauchy_rvs_array(state, native(:2), &
        0.3_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_skewcauchy_rvs_array_f64(2_c_int, encoded, foreign, &
        0.3_dp, 0.0_dp, 1.0_dp, status)
    call compare('skewcauchy ordinary')
    ! skewcauchy: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call skewcauchy_rvs_array(state, native(:0), &
        0.3_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_skewcauchy_rvs_array_f64(0_c_int, encoded, foreign, &
        0.3_dp, 0.0_dp, 1.0_dp, status)
    call compare('skewcauchy empty')
    ! skewcauchy: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call skewcauchy_rvs_array(state, native(:2), &
        0.3_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_skewcauchy_rvs_array_f64(2_c_int, encoded, foreign, &
        0.3_dp, 0.0_dp, -1.0_dp, status)
    call compare('skewcauchy invalid')
    ! dgamma: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call dgamma_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_dgamma_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('dgamma ordinary')
    ! dgamma: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call dgamma_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_dgamma_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('dgamma empty')
    ! dgamma: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call dgamma_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_dgamma_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('dgamma invalid')
    ! laplace_asymmetric: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call laplace_asymmetric_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_laplace_asymmetric_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('laplace_asymmetric ordinary')
    ! laplace_asymmetric: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call laplace_asymmetric_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_laplace_asymmetric_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('laplace_asymmetric empty')
    ! laplace_asymmetric: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call laplace_asymmetric_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_laplace_asymmetric_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('laplace_asymmetric invalid')
    ! truncnorm: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call truncnorm_rvs_array(state, native(:2), &
        -1.0_dp, 2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_truncnorm_rvs_array_f64(2_c_int, encoded, foreign, &
        -1.0_dp, 2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('truncnorm ordinary')
    ! truncnorm: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call truncnorm_rvs_array(state, native(:0), &
        -1.0_dp, 2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_truncnorm_rvs_array_f64(0_c_int, encoded, foreign, &
        -1.0_dp, 2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('truncnorm empty')
    ! truncnorm: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call truncnorm_rvs_array(state, native(:2), &
        -1.0_dp, 2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_truncnorm_rvs_array_f64(2_c_int, encoded, foreign, &
        -1.0_dp, 2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('truncnorm invalid')
    ! loguniform: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call loguniform_rvs_array(state, native(:2), &
        0.05_dp, 2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_loguniform_rvs_array_f64(2_c_int, encoded, foreign, &
        0.05_dp, 2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('loguniform ordinary')
    ! loguniform: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call loguniform_rvs_array(state, native(:0), &
        0.05_dp, 2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_loguniform_rvs_array_f64(0_c_int, encoded, foreign, &
        0.05_dp, 2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('loguniform empty')
    ! loguniform: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call loguniform_rvs_array(state, native(:2), &
        0.05_dp, 2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_loguniform_rvs_array_f64(2_c_int, encoded, foreign, &
        0.05_dp, 2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('loguniform invalid')
    ! foldnorm: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call foldnorm_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_foldnorm_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('foldnorm ordinary')
    ! foldnorm: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call foldnorm_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_foldnorm_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('foldnorm empty')
    ! foldnorm: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call foldnorm_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_foldnorm_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('foldnorm invalid')
    ! foldcauchy: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call foldcauchy_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_foldcauchy_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('foldcauchy ordinary')
    ! foldcauchy: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call foldcauchy_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_foldcauchy_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('foldcauchy empty')
    ! foldcauchy: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call foldcauchy_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_foldcauchy_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('foldcauchy invalid')
    ! recipinvgauss: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call recipinvgauss_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_recipinvgauss_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('recipinvgauss ordinary')
    ! recipinvgauss: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call recipinvgauss_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_recipinvgauss_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('recipinvgauss empty')
    ! recipinvgauss: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call recipinvgauss_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_recipinvgauss_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('recipinvgauss invalid')
    ! truncpareto: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call truncpareto_rvs_array(state, native(:2), &
        2.0_dp, 4.0_dp, -1.0_dp, 0.5_dp)
    call rng_get_state(state, expected)
    call scifort_truncpareto_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 4.0_dp, -1.0_dp, 0.5_dp, status)
    call compare('truncpareto ordinary')
    ! truncpareto: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call truncpareto_rvs_array(state, native(:0), &
        2.0_dp, 4.0_dp, -1.0_dp, 0.5_dp)
    call rng_get_state(state, expected)
    call scifort_truncpareto_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 4.0_dp, -1.0_dp, 0.5_dp, status)
    call compare('truncpareto empty')
    ! truncpareto: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call truncpareto_rvs_array(state, native(:2), &
        2.0_dp, 4.0_dp, -1.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_truncpareto_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 4.0_dp, -1.0_dp, -1.0_dp, status)
    call compare('truncpareto invalid')
    ! exponnorm: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call exponnorm_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_exponnorm_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('exponnorm ordinary')
    ! exponnorm: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call exponnorm_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_exponnorm_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('exponnorm empty')
    ! exponnorm: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call exponnorm_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_exponnorm_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('exponnorm invalid')
    ! johnsonsb: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call johnsonsb_rvs_array(state, native(:2), &
        0.3_dp, 1.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_johnsonsb_rvs_array_f64(2_c_int, encoded, foreign, &
        0.3_dp, 1.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('johnsonsb ordinary')
    ! johnsonsb: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call johnsonsb_rvs_array(state, native(:0), &
        0.3_dp, 1.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_johnsonsb_rvs_array_f64(0_c_int, encoded, foreign, &
        0.3_dp, 1.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('johnsonsb empty')
    ! johnsonsb: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call johnsonsb_rvs_array(state, native(:2), &
        0.3_dp, 1.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_johnsonsb_rvs_array_f64(2_c_int, encoded, foreign, &
        0.3_dp, 1.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('johnsonsb invalid')
    ! johnsonsu: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call johnsonsu_rvs_array(state, native(:2), &
        0.3_dp, 1.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_johnsonsu_rvs_array_f64(2_c_int, encoded, foreign, &
        0.3_dp, 1.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('johnsonsu ordinary')
    ! johnsonsu: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call johnsonsu_rvs_array(state, native(:0), &
        0.3_dp, 1.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_johnsonsu_rvs_array_f64(0_c_int, encoded, foreign, &
        0.3_dp, 1.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('johnsonsu empty')
    ! johnsonsu: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call johnsonsu_rvs_array(state, native(:2), &
        0.3_dp, 1.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_johnsonsu_rvs_array_f64(2_c_int, encoded, foreign, &
        0.3_dp, 1.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('johnsonsu invalid')
    ! trapezoid: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call trapezoid_rvs_array(state, native(:2), &
        0.2_dp, 0.7_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_trapezoid_rvs_array_f64(2_c_int, encoded, foreign, &
        0.2_dp, 0.7_dp, 0.0_dp, 1.0_dp, status)
    call compare('trapezoid ordinary')
    ! trapezoid: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call trapezoid_rvs_array(state, native(:0), &
        0.2_dp, 0.7_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_trapezoid_rvs_array_f64(0_c_int, encoded, foreign, &
        0.2_dp, 0.7_dp, 0.0_dp, 1.0_dp, status)
    call compare('trapezoid empty')
    ! trapezoid: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call trapezoid_rvs_array(state, native(:2), &
        0.2_dp, 0.7_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_trapezoid_rvs_array_f64(2_c_int, encoded, foreign, &
        0.2_dp, 0.7_dp, 0.0_dp, -1.0_dp, status)
    call compare('trapezoid invalid')
    ! burr: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call burr_rvs_array(state, native(:2), &
        1.5_dp, 2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_burr_rvs_array_f64(2_c_int, encoded, foreign, &
        1.5_dp, 2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('burr ordinary')
    ! burr: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call burr_rvs_array(state, native(:0), &
        1.5_dp, 2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_burr_rvs_array_f64(0_c_int, encoded, foreign, &
        1.5_dp, 2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('burr empty')
    ! burr: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call burr_rvs_array(state, native(:2), &
        1.5_dp, 2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_burr_rvs_array_f64(2_c_int, encoded, foreign, &
        1.5_dp, 2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('burr invalid')
    ! mielke: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call mielke_rvs_array(state, native(:2), &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_mielke_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('mielke ordinary')
    ! mielke: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call mielke_rvs_array(state, native(:0), &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_mielke_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('mielke empty')
    ! mielke: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call mielke_rvs_array(state, native(:2), &
        2.0_dp, 3.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_mielke_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('mielke invalid')
    ! gibrat: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call gibrat_rvs_array(state, native(:2), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_gibrat_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('gibrat ordinary')
    ! gibrat: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call gibrat_rvs_array(state, native(:0), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_gibrat_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('gibrat empty')
    ! gibrat: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call gibrat_rvs_array(state, native(:2), &
        0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_gibrat_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, -1.0_dp, status)
    call compare('gibrat invalid')
    ! wrapcauchy: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call wrapcauchy_rvs_array(state, native(:2), &
        0.4_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_wrapcauchy_rvs_array_f64(2_c_int, encoded, foreign, &
        0.4_dp, 0.0_dp, 1.0_dp, status)
    call compare('wrapcauchy ordinary')
    ! wrapcauchy: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call wrapcauchy_rvs_array(state, native(:0), &
        0.4_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_wrapcauchy_rvs_array_f64(0_c_int, encoded, foreign, &
        0.4_dp, 0.0_dp, 1.0_dp, status)
    call compare('wrapcauchy empty')
    ! wrapcauchy: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call wrapcauchy_rvs_array(state, native(:2), &
        0.4_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_wrapcauchy_rvs_array_f64(2_c_int, encoded, foreign, &
        0.4_dp, 0.0_dp, -1.0_dp, status)
    call compare('wrapcauchy invalid')
    ! genextreme: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call genextreme_rvs_array(state, native(:2), &
        0.2_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_genextreme_rvs_array_f64(2_c_int, encoded, foreign, &
        0.2_dp, 0.0_dp, 1.0_dp, status)
    call compare('genextreme ordinary')
    ! genextreme: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call genextreme_rvs_array(state, native(:0), &
        0.2_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_genextreme_rvs_array_f64(0_c_int, encoded, foreign, &
        0.2_dp, 0.0_dp, 1.0_dp, status)
    call compare('genextreme empty')
    ! genextreme: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call genextreme_rvs_array(state, native(:2), &
        0.2_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_genextreme_rvs_array_f64(2_c_int, encoded, foreign, &
        0.2_dp, 0.0_dp, -1.0_dp, status)
    call compare('genextreme invalid')
    ! kappa3: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call kappa3_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_kappa3_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('kappa3 ordinary')
    ! kappa3: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call kappa3_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_kappa3_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('kappa3 empty')
    ! kappa3: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call kappa3_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_kappa3_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('kappa3 invalid')
    ! kappa4: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call kappa4_rvs_array(state, native(:2), &
        0.5_dp, 0.2_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_kappa4_rvs_array_f64(2_c_int, encoded, foreign, &
        0.5_dp, 0.2_dp, 0.0_dp, 1.0_dp, status)
    call compare('kappa4 ordinary')
    ! kappa4: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call kappa4_rvs_array(state, native(:0), &
        0.5_dp, 0.2_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_kappa4_rvs_array_f64(0_c_int, encoded, foreign, &
        0.5_dp, 0.2_dp, 0.0_dp, 1.0_dp, status)
    call compare('kappa4 empty')
    ! kappa4: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call kappa4_rvs_array(state, native(:2), &
        0.5_dp, 0.2_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_kappa4_rvs_array_f64(2_c_int, encoded, foreign, &
        0.5_dp, 0.2_dp, 0.0_dp, -1.0_dp, status)
    call compare('kappa4 invalid')
    ! truncweibull_min: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call truncweibull_min_rvs_array(state, native(:2), &
        2.0_dp, 0.05_dp, 2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_truncweibull_min_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.05_dp, 2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('truncweibull_min ordinary')
    ! truncweibull_min: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call truncweibull_min_rvs_array(state, native(:0), &
        2.0_dp, 0.05_dp, 2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_truncweibull_min_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.05_dp, 2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('truncweibull_min empty')
    ! truncweibull_min: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call truncweibull_min_rvs_array(state, native(:2), &
        2.0_dp, 0.05_dp, 2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_truncweibull_min_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.05_dp, 2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('truncweibull_min invalid')
    ! gengamma: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call gengamma_rvs_array(state, native(:2), &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_gengamma_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('gengamma ordinary')
    ! gengamma: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call gengamma_rvs_array(state, native(:0), &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_gengamma_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('gengamma empty')
    ! gengamma: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call gengamma_rvs_array(state, native(:2), &
        2.0_dp, 3.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_gengamma_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('gengamma invalid')
    ! halfgennorm: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call halfgennorm_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_halfgennorm_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('halfgennorm ordinary')
    ! halfgennorm: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call halfgennorm_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_halfgennorm_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('halfgennorm empty')
    ! halfgennorm: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call halfgennorm_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_halfgennorm_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('halfgennorm invalid')
    ! argus: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call argus_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_argus_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('argus ordinary')
    ! argus: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call argus_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_argus_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('argus empty')
    ! argus: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call argus_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_argus_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('argus invalid')
    ! erlang: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call erlang_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_erlang_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('erlang ordinary')
    ! erlang: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call erlang_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_erlang_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('erlang empty')
    ! erlang: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call erlang_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_erlang_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('erlang invalid')
    ! crystalball: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call crystalball_rvs_array(state, native(:2), &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_crystalball_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('crystalball ordinary')
    ! crystalball: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call crystalball_rvs_array(state, native(:0), &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_crystalball_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('crystalball empty')
    ! crystalball: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call crystalball_rvs_array(state, native(:2), &
        2.0_dp, 3.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_crystalball_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('crystalball invalid')
    ! jf_skew_t: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call jf_skew_t_rvs_array(state, native(:2), &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_jf_skew_t_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('jf_skew_t ordinary')
    ! jf_skew_t: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call jf_skew_t_rvs_array(state, native(:0), &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_jf_skew_t_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('jf_skew_t empty')
    ! jf_skew_t: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call jf_skew_t_rvs_array(state, native(:2), &
        2.0_dp, 3.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_jf_skew_t_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('jf_skew_t invalid')
    ! pearson3: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call pearson3_rvs_array(state, native(:2), &
        0.3_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_pearson3_rvs_array_f64(2_c_int, encoded, foreign, &
        0.3_dp, 0.0_dp, 1.0_dp, status)
    call compare('pearson3 ordinary')
    ! pearson3: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call pearson3_rvs_array(state, native(:0), &
        0.3_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_pearson3_rvs_array_f64(0_c_int, encoded, foreign, &
        0.3_dp, 0.0_dp, 1.0_dp, status)
    call compare('pearson3 empty')
    ! pearson3: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call pearson3_rvs_array(state, native(:2), &
        0.3_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_pearson3_rvs_array_f64(2_c_int, encoded, foreign, &
        0.3_dp, 0.0_dp, -1.0_dp, status)
    call compare('pearson3 invalid')
    ! rel_breitwigner: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call rel_breitwigner_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_rel_breitwigner_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('rel_breitwigner ordinary')
    ! rel_breitwigner: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call rel_breitwigner_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_rel_breitwigner_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('rel_breitwigner empty')
    ! rel_breitwigner: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call rel_breitwigner_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_rel_breitwigner_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('rel_breitwigner invalid')
    ! genexpon: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call genexpon_rvs_array(state, native(:2), &
        1.0_dp, 2.0_dp, 1.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_genexpon_rvs_array_f64(2_c_int, encoded, foreign, &
        1.0_dp, 2.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('genexpon ordinary')
    ! genexpon: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call genexpon_rvs_array(state, native(:0), &
        1.0_dp, 2.0_dp, 1.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_genexpon_rvs_array_f64(0_c_int, encoded, foreign, &
        1.0_dp, 2.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('genexpon empty')
    ! genexpon: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call genexpon_rvs_array(state, native(:2), &
        1.0_dp, 2.0_dp, 1.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_genexpon_rvs_array_f64(2_c_int, encoded, foreign, &
        1.0_dp, 2.0_dp, 1.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('genexpon invalid')
    ! skewnorm: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call skewnorm_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_skewnorm_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('skewnorm ordinary')
    ! skewnorm: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call skewnorm_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_skewnorm_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('skewnorm empty')
    ! skewnorm: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call skewnorm_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_skewnorm_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('skewnorm invalid')
    ! tukeylambda: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call tukeylambda_rvs_array(state, native(:2), &
        0.2_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_tukeylambda_rvs_array_f64(2_c_int, encoded, foreign, &
        0.2_dp, 0.0_dp, 1.0_dp, status)
    call compare('tukeylambda ordinary')
    ! tukeylambda: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call tukeylambda_rvs_array(state, native(:0), &
        0.2_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_tukeylambda_rvs_array_f64(0_c_int, encoded, foreign, &
        0.2_dp, 0.0_dp, 1.0_dp, status)
    call compare('tukeylambda empty')
    ! tukeylambda: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call tukeylambda_rvs_array(state, native(:2), &
        0.2_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_tukeylambda_rvs_array_f64(2_c_int, encoded, foreign, &
        0.2_dp, 0.0_dp, -1.0_dp, status)
    call compare('tukeylambda invalid')
    ! rice: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call rice_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_rice_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('rice ordinary')
    ! rice: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call rice_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_rice_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('rice empty')
    ! rice: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call rice_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_rice_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('rice invalid')
    ! dpareto_lognorm: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call dpareto_lognorm_rvs_array(state, native(:2), &
        0.0_dp, 1.0_dp, 2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_dpareto_lognorm_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, 2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('dpareto_lognorm ordinary')
    ! dpareto_lognorm: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call dpareto_lognorm_rvs_array(state, native(:0), &
        0.0_dp, 1.0_dp, 2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_dpareto_lognorm_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, 2.0_dp, 3.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('dpareto_lognorm empty')
    ! dpareto_lognorm: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call dpareto_lognorm_rvs_array(state, native(:2), &
        0.0_dp, 1.0_dp, 2.0_dp, 3.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_dpareto_lognorm_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, 2.0_dp, 3.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('dpareto_lognorm invalid')
    ! vonmises: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call vonmises_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_vonmises_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('vonmises ordinary')
    ! vonmises: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call vonmises_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_vonmises_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('vonmises empty')
    ! vonmises: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call vonmises_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_vonmises_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('vonmises invalid')
    ! vonmises_line: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call vonmises_line_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_vonmises_line_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('vonmises_line ordinary')
    ! vonmises_line: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call vonmises_line_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_vonmises_line_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('vonmises_line empty')
    ! vonmises_line: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call vonmises_line_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_vonmises_line_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('vonmises_line invalid')
    ! kstwobign: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call kstwobign_rvs_array(state, native(:2), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_kstwobign_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('kstwobign ordinary')
    ! kstwobign: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call kstwobign_rvs_array(state, native(:0), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_kstwobign_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('kstwobign empty')
    ! kstwobign: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call kstwobign_rvs_array(state, native(:2), &
        0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_kstwobign_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, -1.0_dp, status)
    call compare('kstwobign invalid')
    ! irwinhall: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call irwinhall_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_irwinhall_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('irwinhall ordinary')
    ! irwinhall: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call irwinhall_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_irwinhall_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('irwinhall empty')
    ! irwinhall: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call irwinhall_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_irwinhall_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('irwinhall invalid')
    ! ksone: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call ksone_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_ksone_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('ksone ordinary')
    ! ksone: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call ksone_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_ksone_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('ksone empty')
    ! ksone: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call ksone_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_ksone_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('ksone invalid')
    ! kstwo: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call kstwo_rvs_array(state, native(:2), &
        2.0_dp, -0.5_dp, 2.0_dp)
    call rng_get_state(state, expected)
    call scifort_kstwo_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, -0.5_dp, 2.0_dp, status)
    call compare('kstwo ordinary')
    ! kstwo: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call kstwo_rvs_array(state, native(:0), &
        2.0_dp, -0.5_dp, 2.0_dp)
    call rng_get_state(state, expected)
    call scifort_kstwo_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, -0.5_dp, 2.0_dp, status)
    call compare('kstwo empty')
    ! kstwo: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call kstwo_rvs_array(state, native(:2), &
        2.0_dp, -0.5_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_kstwo_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, -0.5_dp, -1.0_dp, status)
    call compare('kstwo invalid')
    ! ncx2: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call ncx2_rvs_array(state, native(:2), &
        3.0_dp, 2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_ncx2_rvs_array_f64(2_c_int, encoded, foreign, &
        3.0_dp, 2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('ncx2 ordinary')
    ! ncx2: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call ncx2_rvs_array(state, native(:0), &
        3.0_dp, 2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_ncx2_rvs_array_f64(0_c_int, encoded, foreign, &
        3.0_dp, 2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('ncx2 empty')
    ! ncx2: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call ncx2_rvs_array(state, native(:2), &
        3.0_dp, 2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_ncx2_rvs_array_f64(2_c_int, encoded, foreign, &
        3.0_dp, 2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('ncx2 invalid')
    ! ncf: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call ncf_rvs_array(state, native(:2), &
        4.0_dp, 5.0_dp, 1.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_ncf_rvs_array_f64(2_c_int, encoded, foreign, &
        4.0_dp, 5.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('ncf ordinary')
    ! ncf: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call ncf_rvs_array(state, native(:0), &
        4.0_dp, 5.0_dp, 1.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_ncf_rvs_array_f64(0_c_int, encoded, foreign, &
        4.0_dp, 5.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('ncf empty')
    ! ncf: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call ncf_rvs_array(state, native(:2), &
        4.0_dp, 5.0_dp, 1.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_ncf_rvs_array_f64(2_c_int, encoded, foreign, &
        4.0_dp, 5.0_dp, 1.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('ncf invalid')
    ! randint: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call randint_rvs_array(state, native(:2), &
        0.0_dp, 5.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_randint_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 5.0_dp, 0.0_dp, status)
    call compare('randint ordinary')
    ! randint: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call randint_rvs_array(state, native(:0), &
        0.0_dp, 5.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_randint_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 5.0_dp, 0.0_dp, status)
    call compare('randint empty')
    ! randint: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call randint_rvs_array(state, native(:2), &
        0.0_dp, 0.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_randint_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 0.0_dp, 0.0_dp, status)
    call compare('randint invalid')
    ! planck: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call planck_rvs_array(state, native(:2), &
        0.7_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_planck_rvs_array_f64(2_c_int, encoded, foreign, &
        0.7_dp, 0.0_dp, status)
    call compare('planck ordinary')
    ! planck: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call planck_rvs_array(state, native(:0), &
        0.7_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_planck_rvs_array_f64(0_c_int, encoded, foreign, &
        0.7_dp, 0.0_dp, status)
    call compare('planck empty')
    ! planck: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call planck_rvs_array(state, native(:2), &
        -1.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_planck_rvs_array_f64(2_c_int, encoded, foreign, &
        -1.0_dp, 0.0_dp, status)
    call compare('planck invalid')
    ! dlaplace: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call dlaplace_rvs_array(state, native(:2), &
        0.7_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_dlaplace_rvs_array_f64(2_c_int, encoded, foreign, &
        0.7_dp, 0.0_dp, status)
    call compare('dlaplace ordinary')
    ! dlaplace: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call dlaplace_rvs_array(state, native(:0), &
        0.7_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_dlaplace_rvs_array_f64(0_c_int, encoded, foreign, &
        0.7_dp, 0.0_dp, status)
    call compare('dlaplace empty')
    ! dlaplace: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call dlaplace_rvs_array(state, native(:2), &
        -1.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_dlaplace_rvs_array_f64(2_c_int, encoded, foreign, &
        -1.0_dp, 0.0_dp, status)
    call compare('dlaplace invalid')
    ! logser: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call logser_rvs_array(state, native(:2), &
        0.4_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_logser_rvs_array_f64(2_c_int, encoded, foreign, &
        0.4_dp, 0.0_dp, status)
    call compare('logser ordinary')
    ! logser: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call logser_rvs_array(state, native(:0), &
        0.4_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_logser_rvs_array_f64(0_c_int, encoded, foreign, &
        0.4_dp, 0.0_dp, status)
    call compare('logser empty')
    ! logser: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call logser_rvs_array(state, native(:2), &
        -1.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_logser_rvs_array_f64(2_c_int, encoded, foreign, &
        -1.0_dp, 0.0_dp, status)
    call compare('logser invalid')
    ! betabinom: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call betabinom_rvs_array(state, native(:2), &
        5.0_dp, 2.0_dp, 3.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_betabinom_rvs_array_f64(2_c_int, encoded, foreign, &
        5.0_dp, 2.0_dp, 3.0_dp, 0.0_dp, status)
    call compare('betabinom ordinary')
    ! betabinom: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call betabinom_rvs_array(state, native(:0), &
        5.0_dp, 2.0_dp, 3.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_betabinom_rvs_array_f64(0_c_int, encoded, foreign, &
        5.0_dp, 2.0_dp, 3.0_dp, 0.0_dp, status)
    call compare('betabinom empty')
    ! betabinom: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call betabinom_rvs_array(state, native(:2), &
        -1.0_dp, 2.0_dp, 3.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_betabinom_rvs_array_f64(2_c_int, encoded, foreign, &
        -1.0_dp, 2.0_dp, 3.0_dp, 0.0_dp, status)
    call compare('betabinom invalid')
    ! hypergeom: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call hypergeom_rvs_array(state, native(:2), &
        12.0_dp, 5.0_dp, 4.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_hypergeom_rvs_array_f64(2_c_int, encoded, foreign, &
        12.0_dp, 5.0_dp, 4.0_dp, 0.0_dp, status)
    call compare('hypergeom ordinary')
    ! hypergeom: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call hypergeom_rvs_array(state, native(:0), &
        12.0_dp, 5.0_dp, 4.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_hypergeom_rvs_array_f64(0_c_int, encoded, foreign, &
        12.0_dp, 5.0_dp, 4.0_dp, 0.0_dp, status)
    call compare('hypergeom empty')
    ! hypergeom: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call hypergeom_rvs_array(state, native(:2), &
        -1.0_dp, 5.0_dp, 4.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_hypergeom_rvs_array_f64(2_c_int, encoded, foreign, &
        -1.0_dp, 5.0_dp, 4.0_dp, 0.0_dp, status)
    call compare('hypergeom invalid')
    ! nhypergeom: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call nhypergeom_rvs_array(state, native(:2), &
        12.0_dp, 5.0_dp, 3.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_nhypergeom_rvs_array_f64(2_c_int, encoded, foreign, &
        12.0_dp, 5.0_dp, 3.0_dp, 0.0_dp, status)
    call compare('nhypergeom ordinary')
    ! nhypergeom: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call nhypergeom_rvs_array(state, native(:0), &
        12.0_dp, 5.0_dp, 3.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_nhypergeom_rvs_array_f64(0_c_int, encoded, foreign, &
        12.0_dp, 5.0_dp, 3.0_dp, 0.0_dp, status)
    call compare('nhypergeom empty')
    ! nhypergeom: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call nhypergeom_rvs_array(state, native(:2), &
        -1.0_dp, 5.0_dp, 3.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_nhypergeom_rvs_array_f64(2_c_int, encoded, foreign, &
        -1.0_dp, 5.0_dp, 3.0_dp, 0.0_dp, status)
    call compare('nhypergeom invalid')
    ! boltzmann: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call boltzmann_rvs_array(state, native(:2), &
        0.7_dp, 5.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_boltzmann_rvs_array_f64(2_c_int, encoded, foreign, &
        0.7_dp, 5.0_dp, 0.0_dp, status)
    call compare('boltzmann ordinary')
    ! boltzmann: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call boltzmann_rvs_array(state, native(:0), &
        0.7_dp, 5.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_boltzmann_rvs_array_f64(0_c_int, encoded, foreign, &
        0.7_dp, 5.0_dp, 0.0_dp, status)
    call compare('boltzmann empty')
    ! boltzmann: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call boltzmann_rvs_array(state, native(:2), &
        -1.0_dp, 5.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_boltzmann_rvs_array_f64(2_c_int, encoded, foreign, &
        -1.0_dp, 5.0_dp, 0.0_dp, status)
    call compare('boltzmann invalid')
    ! betanbinom: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call betanbinom_rvs_array(state, native(:2), &
        3.0_dp, 2.0_dp, 4.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_betanbinom_rvs_array_f64(2_c_int, encoded, foreign, &
        3.0_dp, 2.0_dp, 4.0_dp, 0.0_dp, status)
    call compare('betanbinom ordinary')
    ! betanbinom: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call betanbinom_rvs_array(state, native(:0), &
        3.0_dp, 2.0_dp, 4.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_betanbinom_rvs_array_f64(0_c_int, encoded, foreign, &
        3.0_dp, 2.0_dp, 4.0_dp, 0.0_dp, status)
    call compare('betanbinom empty')
    ! betanbinom: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call betanbinom_rvs_array(state, native(:2), &
        -1.0_dp, 2.0_dp, 4.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_betanbinom_rvs_array_f64(2_c_int, encoded, foreign, &
        -1.0_dp, 2.0_dp, 4.0_dp, 0.0_dp, status)
    call compare('betanbinom invalid')
    ! yulesimon: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call yulesimon_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_yulesimon_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, status)
    call compare('yulesimon ordinary')
    ! yulesimon: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call yulesimon_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_yulesimon_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, status)
    call compare('yulesimon empty')
    ! yulesimon: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call yulesimon_rvs_array(state, native(:2), &
        -1.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_yulesimon_rvs_array_f64(2_c_int, encoded, foreign, &
        -1.0_dp, 0.0_dp, status)
    call compare('yulesimon invalid')
    ! zipf: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call zipf_rvs_array(state, native(:2), &
        2.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_zipf_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, status)
    call compare('zipf ordinary')
    ! zipf: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call zipf_rvs_array(state, native(:0), &
        2.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_zipf_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.0_dp, status)
    call compare('zipf empty')
    ! zipf: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call zipf_rvs_array(state, native(:2), &
        -1.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_zipf_rvs_array_f64(2_c_int, encoded, foreign, &
        -1.0_dp, 0.0_dp, status)
    call compare('zipf invalid')
    ! zipfian: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call zipfian_rvs_array(state, native(:2), &
        2.0_dp, 5.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_zipfian_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 5.0_dp, 0.0_dp, status)
    call compare('zipfian ordinary')
    ! zipfian: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call zipfian_rvs_array(state, native(:0), &
        2.0_dp, 5.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_zipfian_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 5.0_dp, 0.0_dp, status)
    call compare('zipfian empty')
    ! zipfian: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call zipfian_rvs_array(state, native(:2), &
        -1.0_dp, 5.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_zipfian_rvs_array_f64(2_c_int, encoded, foreign, &
        -1.0_dp, 5.0_dp, 0.0_dp, status)
    call compare('zipfian invalid')
    ! geninvgauss: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call geninvgauss_rvs_array(state, native(:2), &
        0.5_dp, 2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_geninvgauss_rvs_array_f64(2_c_int, encoded, foreign, &
        0.5_dp, 2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('geninvgauss ordinary')
    ! geninvgauss: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call geninvgauss_rvs_array(state, native(:0), &
        0.5_dp, 2.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_geninvgauss_rvs_array_f64(0_c_int, encoded, foreign, &
        0.5_dp, 2.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('geninvgauss empty')
    ! geninvgauss: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call geninvgauss_rvs_array(state, native(:2), &
        0.5_dp, 2.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_geninvgauss_rvs_array_f64(2_c_int, encoded, foreign, &
        0.5_dp, 2.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('geninvgauss invalid')
    ! norminvgauss: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call norminvgauss_rvs_array(state, native(:2), &
        2.0_dp, 0.3_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_norminvgauss_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.3_dp, 0.0_dp, 1.0_dp, status)
    call compare('norminvgauss ordinary')
    ! norminvgauss: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call norminvgauss_rvs_array(state, native(:0), &
        2.0_dp, 0.3_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_norminvgauss_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 0.3_dp, 0.0_dp, 1.0_dp, status)
    call compare('norminvgauss empty')
    ! norminvgauss: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call norminvgauss_rvs_array(state, native(:2), &
        2.0_dp, 0.3_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_norminvgauss_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 0.3_dp, 0.0_dp, -1.0_dp, status)
    call compare('norminvgauss invalid')
    ! skellam: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call skellam_rvs_array(state, native(:2), &
        2.0_dp, 3.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_skellam_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, status)
    call compare('skellam ordinary')
    ! skellam: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call skellam_rvs_array(state, native(:0), &
        2.0_dp, 3.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_skellam_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.0_dp, status)
    call compare('skellam empty')
    ! skellam: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call skellam_rvs_array(state, native(:2), &
        -1.0_dp, 3.0_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_skellam_rvs_array_f64(2_c_int, encoded, foreign, &
        -1.0_dp, 3.0_dp, 0.0_dp, status)
    call compare('skellam invalid')
    ! genhyperbolic: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call genhyperbolic_rvs_array(state, native(:2), &
        0.5_dp, 2.0_dp, 0.3_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_genhyperbolic_rvs_array_f64(2_c_int, encoded, foreign, &
        0.5_dp, 2.0_dp, 0.3_dp, 0.0_dp, 1.0_dp, status)
    call compare('genhyperbolic ordinary')
    ! genhyperbolic: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call genhyperbolic_rvs_array(state, native(:0), &
        0.5_dp, 2.0_dp, 0.3_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_genhyperbolic_rvs_array_f64(0_c_int, encoded, foreign, &
        0.5_dp, 2.0_dp, 0.3_dp, 0.0_dp, 1.0_dp, status)
    call compare('genhyperbolic empty')
    ! genhyperbolic: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call genhyperbolic_rvs_array(state, native(:2), &
        0.5_dp, 2.0_dp, 0.3_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_genhyperbolic_rvs_array_f64(2_c_int, encoded, foreign, &
        0.5_dp, 2.0_dp, 0.3_dp, 0.0_dp, -1.0_dp, status)
    call compare('genhyperbolic invalid')
    ! nchypergeom_fisher: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call nchypergeom_fisher_rvs_array(state, native(:2), &
        12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_nchypergeom_fisher_rvs_array_f64(2_c_int, encoded, foreign, &
        12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp, status)
    call compare('nchypergeom_fisher ordinary')
    ! nchypergeom_fisher: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call nchypergeom_fisher_rvs_array(state, native(:0), &
        12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_nchypergeom_fisher_rvs_array_f64(0_c_int, encoded, foreign, &
        12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp, status)
    call compare('nchypergeom_fisher empty')
    ! nchypergeom_fisher: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call nchypergeom_fisher_rvs_array(state, native(:2), &
        -1.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_nchypergeom_fisher_rvs_array_f64(2_c_int, encoded, foreign, &
        -1.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp, status)
    call compare('nchypergeom_fisher invalid')
    ! nct: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call nct_rvs_array(state, native(:2), &
        5.0_dp, 1.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_nct_rvs_array_f64(2_c_int, encoded, foreign, &
        5.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('nct ordinary')
    ! nct: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call nct_rvs_array(state, native(:0), &
        5.0_dp, 1.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_nct_rvs_array_f64(0_c_int, encoded, foreign, &
        5.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('nct empty')
    ! nct: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call nct_rvs_array(state, native(:2), &
        5.0_dp, 1.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_nct_rvs_array_f64(2_c_int, encoded, foreign, &
        5.0_dp, 1.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('nct invalid')
    ! gausshyper: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call gausshyper_rvs_array(state, native(:2), &
        2.0_dp, 3.0_dp, 0.5_dp, 0.4_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_gausshyper_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.5_dp, 0.4_dp, 0.0_dp, 1.0_dp, status)
    call compare('gausshyper ordinary')
    ! gausshyper: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call gausshyper_rvs_array(state, native(:0), &
        2.0_dp, 3.0_dp, 0.5_dp, 0.4_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_gausshyper_rvs_array_f64(0_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.5_dp, 0.4_dp, 0.0_dp, 1.0_dp, status)
    call compare('gausshyper empty')
    ! gausshyper: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call gausshyper_rvs_array(state, native(:2), &
        2.0_dp, 3.0_dp, 0.5_dp, 0.4_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_gausshyper_rvs_array_f64(2_c_int, encoded, foreign, &
        2.0_dp, 3.0_dp, 0.5_dp, 0.4_dp, 0.0_dp, -1.0_dp, status)
    call compare('gausshyper invalid')
    ! landau: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call landau_rvs_array(state, native(:2), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_landau_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('landau ordinary')
    ! landau: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call landau_rvs_array(state, native(:0), &
        0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_landau_rvs_array_f64(0_c_int, encoded, foreign, &
        0.0_dp, 1.0_dp, status)
    call compare('landau empty')
    ! landau: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call landau_rvs_array(state, native(:2), &
        0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_landau_rvs_array_f64(2_c_int, encoded, foreign, &
        0.0_dp, -1.0_dp, status)
    call compare('landau invalid')
    ! nchypergeom_wallenius: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call nchypergeom_wallenius_rvs_array(state, native(:2), &
        12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_nchypergeom_wallenius_rvs_array_f64(2_c_int, encoded, foreign, &
        12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp, status)
    call compare('nchypergeom_wallenius ordinary')
    ! nchypergeom_wallenius: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call nchypergeom_wallenius_rvs_array(state, native(:0), &
        12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_nchypergeom_wallenius_rvs_array_f64(0_c_int, encoded, foreign, &
        12.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp, status)
    call compare('nchypergeom_wallenius empty')
    ! nchypergeom_wallenius: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call nchypergeom_wallenius_rvs_array(state, native(:2), &
        -1.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_nchypergeom_wallenius_rvs_array_f64(2_c_int, encoded, foreign, &
        -1.0_dp, 5.0_dp, 4.0_dp, 1.5_dp, 0.0_dp, status)
    call compare('nchypergeom_wallenius invalid')
    ! poisson_binom: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call poisson_binom_rvs_array(state, native(:2), &
        [0.2_dp, 0.4_dp, 0.7_dp], 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_poisson_binom_rvs_array_f64(2_c_int, 3_c_int, encoded, foreign, &
        [0.2_dp, 0.4_dp, 0.7_dp], 0.0_dp, status)
    call compare('poisson_binom ordinary')
    ! poisson_binom: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call poisson_binom_rvs_array(state, native(:0), &
        [0.2_dp, 0.4_dp, 0.7_dp], 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_poisson_binom_rvs_array_f64(0_c_int, 3_c_int, encoded, foreign, &
        [0.2_dp, 0.4_dp, 0.7_dp], 0.0_dp, status)
    call compare('poisson_binom empty')
    ! poisson_binom: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call poisson_binom_rvs_array(state, native(:2), &
        [-1.0_dp, 0.4_dp, 0.7_dp], 0.0_dp)
    call rng_get_state(state, expected)
    call scifort_poisson_binom_rvs_array_f64(2_c_int, 3_c_int, encoded, foreign, &
        [-1.0_dp, 0.4_dp, 0.7_dp], 0.0_dp, status)
    call compare('poisson_binom invalid')
    ! levy_stable: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call levy_stable_rvs_array(state, native(:2), &
        1.5_dp, 0.3_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_levy_stable_rvs_array_f64(2_c_int, encoded, foreign, &
        1.5_dp, 0.3_dp, 0.0_dp, 1.0_dp, status)
    call compare('levy_stable ordinary')
    ! levy_stable: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call levy_stable_rvs_array(state, native(:0), &
        1.5_dp, 0.3_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_levy_stable_rvs_array_f64(0_c_int, encoded, foreign, &
        1.5_dp, 0.3_dp, 0.0_dp, 1.0_dp, status)
    call compare('levy_stable empty')
    ! levy_stable: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call levy_stable_rvs_array(state, native(:2), &
        1.5_dp, 0.3_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_levy_stable_rvs_array_f64(2_c_int, encoded, foreign, &
        1.5_dp, 0.3_dp, 0.0_dp, -1.0_dp, status)
    call compare('levy_stable invalid')
    ! studentized_range: ordinary
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call studentized_range_rvs_array(state, native(:2), &
        3.0_dp, 10.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_studentized_range_rvs_array_f64(2_c_int, encoded, foreign, &
        3.0_dp, 10.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('studentized_range ordinary')
    ! studentized_range: empty
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call studentized_range_rvs_array(state, native(:0), &
        3.0_dp, 10.0_dp, 0.0_dp, 1.0_dp)
    call rng_get_state(state, expected)
    call scifort_studentized_range_rvs_array_f64(0_c_int, encoded, foreign, &
        3.0_dp, 10.0_dp, 0.0_dp, 1.0_dp, status)
    call compare('studentized_range empty')
    ! studentized_range: invalid
    call rng_seed(state, 12345)
    call rng_get_state(state, encoded)
    native = 77.0_dp
    foreign = 77.0_dp
    call studentized_range_rvs_array(state, native(:2), &
        3.0_dp, 10.0_dp, 0.0_dp, -1.0_dp)
    call rng_get_state(state, expected)
    call scifort_studentized_range_rvs_array_f64(2_c_int, encoded, foreign, &
        3.0_dp, 10.0_dp, 0.0_dp, -1.0_dp, status)
    call compare('studentized_range invalid')
    print '(a,i0)', 'sampling native/C cases: ', cases
contains
    subroutine compare(label)
        character(*), intent(in) :: label !! family and scenario to identify a failure
        integer :: i
        if (status /= 0 .or. any(encoded /= expected)) then
            print *, label, ': status/state mismatch', status
            stop 1
        end if
        do i = 1, size(native)
            if (ieee_is_nan(native(i)) .and. ieee_is_nan(foreign(i))) cycle
            if (native(i) /= foreign(i)) then
                print *, label, ': sample mismatch', native(i), foreign(i)
                stop 2
            end if
        end do
        cases = cases + 1
    end subroutine compare
end program test_sampling_c_api
