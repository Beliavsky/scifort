! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
program test_likelihood_continuous_c_api
    use, intrinsic :: iso_c_binding, only : c_int
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, &
        ieee_positive_inf, ieee_is_nan, ieee_is_negative
    use scifort_kinds, only : dp
    use scifort_likelihood, only : &
        normal_loglikelihood, &
        normal_nnlf, &
        exponential_loglikelihood, &
        exponential_nnlf, &
        logistic_loglikelihood, &
        logistic_nnlf, &
        laplace_loglikelihood, &
        laplace_nnlf, &
        cauchy_loglikelihood, &
        cauchy_nnlf, &
        rayleigh_loglikelihood, &
        rayleigh_nnlf, &
        halfnorm_loglikelihood, &
        halfnorm_nnlf, &
        halfcauchy_loglikelihood, &
        halfcauchy_nnlf, &
        halflogistic_loglikelihood, &
        halflogistic_nnlf, &
        gumbel_r_loglikelihood, &
        gumbel_r_nnlf, &
        gumbel_l_loglikelihood, &
        gumbel_l_nnlf, &
        uniform_loglikelihood, &
        uniform_nnlf, &
        weibull_loglikelihood, &
        weibull_nnlf, &
        lognormal_loglikelihood, &
        lognormal_nnlf, &
        gamma_loglikelihood, &
        gamma_nnlf, &
        beta_loglikelihood, &
        beta_nnlf, &
        invgamma_loglikelihood, &
        invgamma_nnlf, &
        betaprime_loglikelihood, &
        betaprime_nnlf, &
        burr_loglikelihood, &
        burr_nnlf, &
        burr12_loglikelihood, &
        burr12_nnlf, &
        chi2_loglikelihood, &
        chi2_nnlf, &
        t_loglikelihood, &
        t_nnlf, &
        pareto_loglikelihood, &
        pareto_nnlf, &
        f_loglikelihood, &
        f_nnlf, &
        powerlaw_loglikelihood, &
        powerlaw_nnlf, &
        triang_loglikelihood, &
        triang_nnlf, &
        genpareto_loglikelihood, &
        genpareto_nnlf, &
        arcsine_loglikelihood, &
        arcsine_nnlf, &
        lomax_loglikelihood, &
        lomax_nnlf, &
        chi_loglikelihood, &
        chi_nnlf, &
        maxwell_loglikelihood, &
        maxwell_nnlf, &
        cosine_loglikelihood, &
        cosine_nnlf, &
        semicircular_loglikelihood, &
        semicircular_nnlf, &
        anglit_loglikelihood, &
        anglit_nnlf, &
        moyal_loglikelihood, &
        moyal_nnlf, &
        hypsecant_loglikelihood, &
        hypsecant_nnlf, &
        invgauss_loglikelihood, &
        invgauss_nnlf, &
        levy_loglikelihood, &
        levy_nnlf, &
        loglaplace_loglikelihood, &
        loglaplace_nnlf, &
        bradford_loglikelihood, &
        bradford_nnlf, &
        truncexpon_loglikelihood, &
        truncexpon_nnlf, &
        fisk_loglikelihood, &
        fisk_nnlf, &
        dweibull_loglikelihood, &
        dweibull_nnlf, &
        alpha_loglikelihood, &
        alpha_nnlf, &
        fatiguelife_loglikelihood, &
        fatiguelife_nnlf, &
        genlogistic_loglikelihood, &
        genlogistic_nnlf, &
        gennorm_loglikelihood, &
        gennorm_nnlf, &
        nakagami_loglikelihood, &
        nakagami_nnlf, &
        powernorm_loglikelihood, &
        powernorm_nnlf, &
        loggamma_loglikelihood, &
        loggamma_nnlf, &
        wald_loglikelihood, &
        wald_nnlf, &
        gompertz_loglikelihood, &
        gompertz_nnlf, &
        invweibull_loglikelihood, &
        invweibull_nnlf, &
        genhalflogistic_loglikelihood, &
        genhalflogistic_nnlf, &
        exponpow_loglikelihood, &
        exponpow_nnlf, &
        exponweib_loglikelihood, &
        exponweib_nnlf, &
        powerlognorm_loglikelihood, &
        powerlognorm_nnlf, &
        levy_l_loglikelihood, &
        levy_l_nnlf, &
        weibull_max_loglikelihood, &
        weibull_max_nnlf, &
        rdist_loglikelihood, &
        rdist_nnlf, &
        skewcauchy_loglikelihood, &
        skewcauchy_nnlf, &
        dgamma_loglikelihood, &
        dgamma_nnlf, &
        laplace_asymmetric_loglikelihood, &
        laplace_asymmetric_nnlf, &
        truncnorm_loglikelihood, &
        truncnorm_nnlf, &
        loguniform_loglikelihood, &
        loguniform_nnlf, &
        foldnorm_loglikelihood, &
        foldnorm_nnlf, &
        foldcauchy_loglikelihood, &
        foldcauchy_nnlf, &
        recipinvgauss_loglikelihood, &
        recipinvgauss_nnlf, &
        truncpareto_loglikelihood, &
        truncpareto_nnlf, &
        exponnorm_loglikelihood, &
        exponnorm_nnlf, &
        johnsonsb_loglikelihood, &
        johnsonsb_nnlf, &
        johnsonsu_loglikelihood, &
        johnsonsu_nnlf, &
        trapezoid_loglikelihood, &
        trapezoid_nnlf, &
        mielke_loglikelihood, &
        mielke_nnlf, &
        gibrat_loglikelihood, &
        gibrat_nnlf, &
        wrapcauchy_loglikelihood, &
        wrapcauchy_nnlf, &
        genextreme_loglikelihood, &
        genextreme_nnlf, &
        kappa3_loglikelihood, &
        kappa3_nnlf, &
        kappa4_loglikelihood, &
        kappa4_nnlf, &
        truncweibull_min_loglikelihood, &
        truncweibull_min_nnlf, &
        gengamma_loglikelihood, &
        gengamma_nnlf, &
        halfgennorm_loglikelihood, &
        halfgennorm_nnlf, &
        argus_loglikelihood, &
        argus_nnlf, &
        erlang_loglikelihood, &
        erlang_nnlf, &
        crystalball_loglikelihood, &
        crystalball_nnlf, &
        jf_skew_t_loglikelihood, &
        jf_skew_t_nnlf, &
        pearson3_loglikelihood, &
        pearson3_nnlf, &
        rel_breitwigner_loglikelihood, &
        rel_breitwigner_nnlf, &
        genexpon_loglikelihood, &
        genexpon_nnlf, &
        skewnorm_loglikelihood, &
        skewnorm_nnlf, &
        tukeylambda_loglikelihood, &
        tukeylambda_nnlf, &
        rice_loglikelihood, &
        rice_nnlf, &
        dpareto_lognorm_loglikelihood, &
        dpareto_lognorm_nnlf, &
        vonmises_loglikelihood, &
        vonmises_nnlf, &
        vonmises_line_loglikelihood, &
        vonmises_line_nnlf, &
        kstwobign_loglikelihood, &
        kstwobign_nnlf, &
        irwinhall_loglikelihood, &
        irwinhall_nnlf, &
        ksone_loglikelihood, &
        ksone_nnlf, &
        kstwo_loglikelihood, &
        kstwo_nnlf, &
        levy_stable_loglikelihood, &
        levy_stable_nnlf, &
        studentized_range_loglikelihood, &
        studentized_range_nnlf, &
        ncx2_loglikelihood, &
        ncx2_nnlf, &
        ncf_loglikelihood, &
        ncf_nnlf, &
        geninvgauss_loglikelihood, &
        geninvgauss_nnlf, &
        norminvgauss_loglikelihood, &
        norminvgauss_nnlf, &
        genhyperbolic_loglikelihood, &
        genhyperbolic_nnlf, &
        nct_loglikelihood, &
        nct_nnlf, &
        gausshyper_loglikelihood, &
        gausshyper_nnlf, &
        landau_loglikelihood, &
        landau_nnlf
    use scifort_c_api_generated_continuous_likelihood
    implicit none
    real(dp) :: data(3),value,expected
    integer(c_int) :: status

    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = normal_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_normal_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('normal_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = normal_loglikelihood(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_normal_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('normal_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = normal_loglikelihood(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_normal_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('normal_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = normal_loglikelihood(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_normal_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('normal_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = normal_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_normal_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('normal_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = normal_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_normal_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('normal_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = normal_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_normal_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('normal_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = normal_nnlf(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_normal_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('normal_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = normal_nnlf(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_normal_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('normal_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = normal_nnlf(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_normal_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('normal_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = normal_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_normal_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('normal_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = normal_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_normal_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('normal_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponential_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_exponential_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('exponential_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponential_loglikelihood(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_exponential_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('exponential_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponential_loglikelihood(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_exponential_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('exponential_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponential_loglikelihood(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_exponential_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('exponential_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = exponential_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_exponential_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('exponential_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = exponential_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_exponential_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('exponential_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponential_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_exponential_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('exponential_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponential_nnlf(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_exponential_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('exponential_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponential_nnlf(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_exponential_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('exponential_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponential_nnlf(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_exponential_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('exponential_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = exponential_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_exponential_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('exponential_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = exponential_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_exponential_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('exponential_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = logistic_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_logistic_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('logistic_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = logistic_loglikelihood(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_logistic_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('logistic_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = logistic_loglikelihood(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_logistic_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('logistic_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = logistic_loglikelihood(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_logistic_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('logistic_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = logistic_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_logistic_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('logistic_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = logistic_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_logistic_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('logistic_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = logistic_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_logistic_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('logistic_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = logistic_nnlf(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_logistic_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('logistic_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = logistic_nnlf(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_logistic_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('logistic_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = logistic_nnlf(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_logistic_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('logistic_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = logistic_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_logistic_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('logistic_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = logistic_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_logistic_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('logistic_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = laplace_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_laplace_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('laplace_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = laplace_loglikelihood(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_laplace_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('laplace_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = laplace_loglikelihood(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_laplace_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('laplace_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = laplace_loglikelihood(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_laplace_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('laplace_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = laplace_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_laplace_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('laplace_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = laplace_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_laplace_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('laplace_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = laplace_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_laplace_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('laplace_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = laplace_nnlf(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_laplace_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('laplace_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = laplace_nnlf(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_laplace_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('laplace_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = laplace_nnlf(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_laplace_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('laplace_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = laplace_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_laplace_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('laplace_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = laplace_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_laplace_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('laplace_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = cauchy_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_cauchy_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('cauchy_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = cauchy_loglikelihood(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_cauchy_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('cauchy_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = cauchy_loglikelihood(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_cauchy_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('cauchy_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = cauchy_loglikelihood(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_cauchy_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('cauchy_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = cauchy_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_cauchy_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('cauchy_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = cauchy_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_cauchy_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('cauchy_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = cauchy_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_cauchy_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('cauchy_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = cauchy_nnlf(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_cauchy_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('cauchy_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = cauchy_nnlf(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_cauchy_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('cauchy_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = cauchy_nnlf(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_cauchy_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('cauchy_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = cauchy_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_cauchy_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('cauchy_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = cauchy_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_cauchy_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('cauchy_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rayleigh_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_rayleigh_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('rayleigh_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rayleigh_loglikelihood(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_rayleigh_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('rayleigh_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rayleigh_loglikelihood(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_rayleigh_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('rayleigh_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rayleigh_loglikelihood(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_rayleigh_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('rayleigh_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = rayleigh_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_rayleigh_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('rayleigh_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = rayleigh_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_rayleigh_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('rayleigh_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rayleigh_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_rayleigh_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('rayleigh_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rayleigh_nnlf(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_rayleigh_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('rayleigh_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rayleigh_nnlf(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_rayleigh_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('rayleigh_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rayleigh_nnlf(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_rayleigh_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('rayleigh_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = rayleigh_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_rayleigh_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('rayleigh_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = rayleigh_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_rayleigh_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('rayleigh_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halfnorm_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_halfnorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('halfnorm_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halfnorm_loglikelihood(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_halfnorm_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('halfnorm_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halfnorm_loglikelihood(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_halfnorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('halfnorm_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halfnorm_loglikelihood(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_halfnorm_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('halfnorm_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = halfnorm_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_halfnorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('halfnorm_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = halfnorm_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_halfnorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('halfnorm_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halfnorm_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_halfnorm_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('halfnorm_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halfnorm_nnlf(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_halfnorm_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('halfnorm_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halfnorm_nnlf(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_halfnorm_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('halfnorm_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halfnorm_nnlf(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_halfnorm_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('halfnorm_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = halfnorm_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_halfnorm_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('halfnorm_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = halfnorm_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_halfnorm_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('halfnorm_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halfcauchy_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_halfcauchy_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('halfcauchy_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halfcauchy_loglikelihood(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_halfcauchy_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('halfcauchy_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halfcauchy_loglikelihood(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_halfcauchy_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('halfcauchy_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halfcauchy_loglikelihood(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_halfcauchy_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('halfcauchy_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = halfcauchy_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_halfcauchy_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('halfcauchy_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = halfcauchy_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_halfcauchy_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('halfcauchy_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halfcauchy_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_halfcauchy_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('halfcauchy_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halfcauchy_nnlf(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_halfcauchy_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('halfcauchy_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halfcauchy_nnlf(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_halfcauchy_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('halfcauchy_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halfcauchy_nnlf(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_halfcauchy_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('halfcauchy_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = halfcauchy_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_halfcauchy_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('halfcauchy_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = halfcauchy_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_halfcauchy_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('halfcauchy_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halflogistic_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_halflogistic_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('halflogistic_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halflogistic_loglikelihood(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_halflogistic_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('halflogistic_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halflogistic_loglikelihood(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_halflogistic_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('halflogistic_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halflogistic_loglikelihood(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_halflogistic_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('halflogistic_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = halflogistic_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_halflogistic_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('halflogistic_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = halflogistic_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_halflogistic_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('halflogistic_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halflogistic_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_halflogistic_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('halflogistic_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halflogistic_nnlf(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_halflogistic_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('halflogistic_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halflogistic_nnlf(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_halflogistic_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('halflogistic_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halflogistic_nnlf(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_halflogistic_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('halflogistic_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = halflogistic_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_halflogistic_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('halflogistic_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = halflogistic_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_halflogistic_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('halflogistic_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gumbel_r_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_gumbel_r_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('gumbel_r_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gumbel_r_loglikelihood(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_gumbel_r_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('gumbel_r_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gumbel_r_loglikelihood(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_gumbel_r_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('gumbel_r_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gumbel_r_loglikelihood(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_gumbel_r_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('gumbel_r_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = gumbel_r_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_gumbel_r_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('gumbel_r_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = gumbel_r_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_gumbel_r_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('gumbel_r_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gumbel_r_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_gumbel_r_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('gumbel_r_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gumbel_r_nnlf(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_gumbel_r_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('gumbel_r_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gumbel_r_nnlf(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_gumbel_r_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('gumbel_r_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gumbel_r_nnlf(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_gumbel_r_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('gumbel_r_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = gumbel_r_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_gumbel_r_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('gumbel_r_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = gumbel_r_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_gumbel_r_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('gumbel_r_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gumbel_l_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_gumbel_l_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('gumbel_l_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gumbel_l_loglikelihood(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_gumbel_l_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('gumbel_l_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gumbel_l_loglikelihood(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_gumbel_l_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('gumbel_l_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gumbel_l_loglikelihood(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_gumbel_l_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('gumbel_l_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = gumbel_l_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_gumbel_l_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('gumbel_l_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = gumbel_l_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_gumbel_l_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('gumbel_l_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gumbel_l_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_gumbel_l_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('gumbel_l_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gumbel_l_nnlf(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_gumbel_l_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('gumbel_l_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gumbel_l_nnlf(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_gumbel_l_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('gumbel_l_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gumbel_l_nnlf(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_gumbel_l_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('gumbel_l_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = gumbel_l_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_gumbel_l_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('gumbel_l_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = gumbel_l_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_gumbel_l_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('gumbel_l_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = uniform_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_uniform_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('uniform_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = uniform_loglikelihood(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_uniform_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('uniform_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = uniform_loglikelihood(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_uniform_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('uniform_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = uniform_loglikelihood(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_uniform_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('uniform_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = uniform_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_uniform_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('uniform_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = uniform_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_uniform_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('uniform_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = uniform_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_uniform_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('uniform_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = uniform_nnlf(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_uniform_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('uniform_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = uniform_nnlf(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_uniform_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('uniform_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = uniform_nnlf(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_uniform_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('uniform_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = uniform_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_uniform_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('uniform_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = uniform_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_uniform_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('uniform_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = weibull_loglikelihood(data(:3), &
        1.5_dp,0.0_dp,1.0_dp)
    call scifort_weibull_loglikelihood_f64( &
        3_c_int,data(:3), &
        1.5_dp,0.0_dp,1.0_dp,value,status)
    call check_result('weibull_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = weibull_loglikelihood(data(:0), &
        1.5_dp,0.0_dp,1.0_dp)
    call scifort_weibull_loglikelihood_f64( &
        0_c_int,data(:0), &
        1.5_dp,0.0_dp,1.0_dp,value,status)
    call check_result('weibull_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = weibull_loglikelihood(data(:3), &
        1.5_dp,0.0_dp,0.0_dp)
    call scifort_weibull_loglikelihood_f64( &
        3_c_int,data(:3), &
        1.5_dp,0.0_dp,0.0_dp,value,status)
    call check_result('weibull_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = weibull_loglikelihood(data(:0), &
        1.5_dp,0.0_dp,0.0_dp)
    call scifort_weibull_loglikelihood_f64( &
        0_c_int,data(:0), &
        1.5_dp,0.0_dp,0.0_dp,value,status)
    call check_result('weibull_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = weibull_loglikelihood(data(:3), &
        1.5_dp,0.0_dp,1.0_dp)
    call scifort_weibull_loglikelihood_f64( &
        3_c_int,data(:3), &
        1.5_dp,0.0_dp,1.0_dp,value,status)
    call check_result('weibull_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = weibull_loglikelihood(data(:3), &
        1.5_dp,0.0_dp,1.0_dp)
    call scifort_weibull_loglikelihood_f64( &
        3_c_int,data(:3), &
        1.5_dp,0.0_dp,1.0_dp,value,status)
    call check_result('weibull_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = weibull_nnlf(data(:3), &
        1.5_dp,0.0_dp,1.0_dp)
    call scifort_weibull_nnlf_f64( &
        3_c_int,data(:3), &
        1.5_dp,0.0_dp,1.0_dp,value,status)
    call check_result('weibull_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = weibull_nnlf(data(:0), &
        1.5_dp,0.0_dp,1.0_dp)
    call scifort_weibull_nnlf_f64( &
        0_c_int,data(:0), &
        1.5_dp,0.0_dp,1.0_dp,value,status)
    call check_result('weibull_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = weibull_nnlf(data(:3), &
        1.5_dp,0.0_dp,0.0_dp)
    call scifort_weibull_nnlf_f64( &
        3_c_int,data(:3), &
        1.5_dp,0.0_dp,0.0_dp,value,status)
    call check_result('weibull_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = weibull_nnlf(data(:0), &
        1.5_dp,0.0_dp,0.0_dp)
    call scifort_weibull_nnlf_f64( &
        0_c_int,data(:0), &
        1.5_dp,0.0_dp,0.0_dp,value,status)
    call check_result('weibull_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = weibull_nnlf(data(:3), &
        1.5_dp,0.0_dp,1.0_dp)
    call scifort_weibull_nnlf_f64( &
        3_c_int,data(:3), &
        1.5_dp,0.0_dp,1.0_dp,value,status)
    call check_result('weibull_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = weibull_nnlf(data(:3), &
        1.5_dp,0.0_dp,1.0_dp)
    call scifort_weibull_nnlf_f64( &
        3_c_int,data(:3), &
        1.5_dp,0.0_dp,1.0_dp,value,status)
    call check_result('weibull_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = lognormal_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_lognormal_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('lognormal_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = lognormal_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_lognormal_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('lognormal_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = lognormal_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_lognormal_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('lognormal_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = lognormal_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_lognormal_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('lognormal_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = lognormal_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_lognormal_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('lognormal_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = lognormal_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_lognormal_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('lognormal_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = lognormal_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_lognormal_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('lognormal_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = lognormal_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_lognormal_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('lognormal_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = lognormal_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_lognormal_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('lognormal_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = lognormal_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_lognormal_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('lognormal_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = lognormal_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_lognormal_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('lognormal_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = lognormal_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_lognormal_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('lognormal_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gamma_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_gamma_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gamma_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gamma_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_gamma_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gamma_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gamma_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_gamma_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('gamma_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gamma_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_gamma_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('gamma_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = gamma_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_gamma_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gamma_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = gamma_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_gamma_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gamma_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gamma_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_gamma_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gamma_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gamma_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_gamma_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gamma_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gamma_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_gamma_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('gamma_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gamma_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_gamma_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('gamma_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = gamma_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_gamma_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gamma_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = gamma_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_gamma_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gamma_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = beta_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_beta_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('beta_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = beta_loglikelihood(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_beta_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('beta_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = beta_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_beta_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('beta_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = beta_loglikelihood(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_beta_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('beta_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = beta_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_beta_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('beta_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = beta_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_beta_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('beta_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = beta_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_beta_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('beta_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = beta_nnlf(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_beta_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('beta_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = beta_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_beta_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('beta_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = beta_nnlf(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_beta_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('beta_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = beta_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_beta_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('beta_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = beta_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_beta_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('beta_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = invgamma_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_invgamma_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('invgamma_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = invgamma_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_invgamma_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('invgamma_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = invgamma_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_invgamma_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('invgamma_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = invgamma_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_invgamma_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('invgamma_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = invgamma_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_invgamma_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('invgamma_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = invgamma_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_invgamma_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('invgamma_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = invgamma_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_invgamma_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('invgamma_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = invgamma_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_invgamma_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('invgamma_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = invgamma_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_invgamma_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('invgamma_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = invgamma_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_invgamma_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('invgamma_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = invgamma_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_invgamma_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('invgamma_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = invgamma_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_invgamma_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('invgamma_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = betaprime_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_betaprime_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('betaprime_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = betaprime_loglikelihood(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_betaprime_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('betaprime_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = betaprime_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_betaprime_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('betaprime_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = betaprime_loglikelihood(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_betaprime_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('betaprime_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = betaprime_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_betaprime_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('betaprime_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = betaprime_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_betaprime_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('betaprime_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = betaprime_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_betaprime_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('betaprime_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = betaprime_nnlf(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_betaprime_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('betaprime_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = betaprime_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_betaprime_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('betaprime_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = betaprime_nnlf(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_betaprime_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('betaprime_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = betaprime_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_betaprime_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('betaprime_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = betaprime_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_betaprime_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('betaprime_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = burr_loglikelihood(data(:3), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_burr_loglikelihood_f64( &
        3_c_int,data(:3), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('burr_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = burr_loglikelihood(data(:0), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_burr_loglikelihood_f64( &
        0_c_int,data(:0), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('burr_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = burr_loglikelihood(data(:3), &
        1.5_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_burr_loglikelihood_f64( &
        3_c_int,data(:3), &
        1.5_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('burr_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = burr_loglikelihood(data(:0), &
        1.5_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_burr_loglikelihood_f64( &
        0_c_int,data(:0), &
        1.5_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('burr_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = burr_loglikelihood(data(:3), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_burr_loglikelihood_f64( &
        3_c_int,data(:3), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('burr_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = burr_loglikelihood(data(:3), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_burr_loglikelihood_f64( &
        3_c_int,data(:3), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('burr_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = burr_nnlf(data(:3), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_burr_nnlf_f64( &
        3_c_int,data(:3), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('burr_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = burr_nnlf(data(:0), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_burr_nnlf_f64( &
        0_c_int,data(:0), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('burr_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = burr_nnlf(data(:3), &
        1.5_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_burr_nnlf_f64( &
        3_c_int,data(:3), &
        1.5_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('burr_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = burr_nnlf(data(:0), &
        1.5_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_burr_nnlf_f64( &
        0_c_int,data(:0), &
        1.5_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('burr_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = burr_nnlf(data(:3), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_burr_nnlf_f64( &
        3_c_int,data(:3), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('burr_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = burr_nnlf(data(:3), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_burr_nnlf_f64( &
        3_c_int,data(:3), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('burr_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = burr12_loglikelihood(data(:3), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_burr12_loglikelihood_f64( &
        3_c_int,data(:3), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('burr12_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = burr12_loglikelihood(data(:0), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_burr12_loglikelihood_f64( &
        0_c_int,data(:0), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('burr12_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = burr12_loglikelihood(data(:3), &
        1.5_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_burr12_loglikelihood_f64( &
        3_c_int,data(:3), &
        1.5_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('burr12_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = burr12_loglikelihood(data(:0), &
        1.5_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_burr12_loglikelihood_f64( &
        0_c_int,data(:0), &
        1.5_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('burr12_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = burr12_loglikelihood(data(:3), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_burr12_loglikelihood_f64( &
        3_c_int,data(:3), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('burr12_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = burr12_loglikelihood(data(:3), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_burr12_loglikelihood_f64( &
        3_c_int,data(:3), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('burr12_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = burr12_nnlf(data(:3), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_burr12_nnlf_f64( &
        3_c_int,data(:3), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('burr12_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = burr12_nnlf(data(:0), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_burr12_nnlf_f64( &
        0_c_int,data(:0), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('burr12_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = burr12_nnlf(data(:3), &
        1.5_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_burr12_nnlf_f64( &
        3_c_int,data(:3), &
        1.5_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('burr12_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = burr12_nnlf(data(:0), &
        1.5_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_burr12_nnlf_f64( &
        0_c_int,data(:0), &
        1.5_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('burr12_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = burr12_nnlf(data(:3), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_burr12_nnlf_f64( &
        3_c_int,data(:3), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('burr12_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = burr12_nnlf(data(:3), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_burr12_nnlf_f64( &
        3_c_int,data(:3), &
        1.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('burr12_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = chi2_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_chi2_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('chi2_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = chi2_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_chi2_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('chi2_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = chi2_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_chi2_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('chi2_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = chi2_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_chi2_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('chi2_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = chi2_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_chi2_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('chi2_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = chi2_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_chi2_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('chi2_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = chi2_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_chi2_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('chi2_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = chi2_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_chi2_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('chi2_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = chi2_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_chi2_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('chi2_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = chi2_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_chi2_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('chi2_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = chi2_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_chi2_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('chi2_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = chi2_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_chi2_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('chi2_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = t_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_t_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('t_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = t_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_t_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('t_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = t_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_t_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('t_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = t_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_t_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('t_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = t_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_t_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('t_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = t_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_t_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('t_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = t_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_t_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('t_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = t_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_t_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('t_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = t_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_t_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('t_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = t_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_t_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('t_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = t_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_t_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('t_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = t_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_t_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('t_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = pareto_loglikelihood(data(:3), &
        2.0_dp,-1.0_dp,0.5_dp)
    call scifort_pareto_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,-1.0_dp,0.5_dp,value,status)
    call check_result('pareto_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = pareto_loglikelihood(data(:0), &
        2.0_dp,-1.0_dp,0.5_dp)
    call scifort_pareto_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,-1.0_dp,0.5_dp,value,status)
    call check_result('pareto_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = pareto_loglikelihood(data(:3), &
        2.0_dp,-1.0_dp,0.0_dp)
    call scifort_pareto_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,-1.0_dp,0.0_dp,value,status)
    call check_result('pareto_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = pareto_loglikelihood(data(:0), &
        2.0_dp,-1.0_dp,0.0_dp)
    call scifort_pareto_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,-1.0_dp,0.0_dp,value,status)
    call check_result('pareto_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = pareto_loglikelihood(data(:3), &
        2.0_dp,-1.0_dp,0.5_dp)
    call scifort_pareto_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,-1.0_dp,0.5_dp,value,status)
    call check_result('pareto_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = pareto_loglikelihood(data(:3), &
        2.0_dp,-1.0_dp,0.5_dp)
    call scifort_pareto_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,-1.0_dp,0.5_dp,value,status)
    call check_result('pareto_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = pareto_nnlf(data(:3), &
        2.0_dp,-1.0_dp,0.5_dp)
    call scifort_pareto_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,-1.0_dp,0.5_dp,value,status)
    call check_result('pareto_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = pareto_nnlf(data(:0), &
        2.0_dp,-1.0_dp,0.5_dp)
    call scifort_pareto_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,-1.0_dp,0.5_dp,value,status)
    call check_result('pareto_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = pareto_nnlf(data(:3), &
        2.0_dp,-1.0_dp,0.0_dp)
    call scifort_pareto_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,-1.0_dp,0.0_dp,value,status)
    call check_result('pareto_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = pareto_nnlf(data(:0), &
        2.0_dp,-1.0_dp,0.0_dp)
    call scifort_pareto_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,-1.0_dp,0.0_dp,value,status)
    call check_result('pareto_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = pareto_nnlf(data(:3), &
        2.0_dp,-1.0_dp,0.5_dp)
    call scifort_pareto_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,-1.0_dp,0.5_dp,value,status)
    call check_result('pareto_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = pareto_nnlf(data(:3), &
        2.0_dp,-1.0_dp,0.5_dp)
    call scifort_pareto_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,-1.0_dp,0.5_dp,value,status)
    call check_result('pareto_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = f_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_f_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('f_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = f_loglikelihood(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_f_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('f_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = f_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_f_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('f_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = f_loglikelihood(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_f_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('f_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = f_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_f_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('f_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = f_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_f_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('f_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = f_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_f_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('f_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = f_nnlf(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_f_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('f_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = f_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_f_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('f_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = f_nnlf(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_f_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('f_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = f_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_f_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('f_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = f_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_f_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('f_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = powerlaw_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_powerlaw_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('powerlaw_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = powerlaw_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_powerlaw_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('powerlaw_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = powerlaw_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_powerlaw_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('powerlaw_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = powerlaw_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_powerlaw_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('powerlaw_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = powerlaw_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_powerlaw_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('powerlaw_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = powerlaw_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_powerlaw_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('powerlaw_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = powerlaw_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_powerlaw_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('powerlaw_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = powerlaw_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_powerlaw_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('powerlaw_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = powerlaw_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_powerlaw_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('powerlaw_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = powerlaw_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_powerlaw_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('powerlaw_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = powerlaw_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_powerlaw_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('powerlaw_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = powerlaw_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_powerlaw_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('powerlaw_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = triang_loglikelihood(data(:3), &
        0.4_dp,0.0_dp,1.0_dp)
    call scifort_triang_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,1.0_dp,value,status)
    call check_result('triang_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = triang_loglikelihood(data(:0), &
        0.4_dp,0.0_dp,1.0_dp)
    call scifort_triang_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.4_dp,0.0_dp,1.0_dp,value,status)
    call check_result('triang_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = triang_loglikelihood(data(:3), &
        0.4_dp,0.0_dp,0.0_dp)
    call scifort_triang_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,0.0_dp,value,status)
    call check_result('triang_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = triang_loglikelihood(data(:0), &
        0.4_dp,0.0_dp,0.0_dp)
    call scifort_triang_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.4_dp,0.0_dp,0.0_dp,value,status)
    call check_result('triang_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = triang_loglikelihood(data(:3), &
        0.4_dp,0.0_dp,1.0_dp)
    call scifort_triang_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,1.0_dp,value,status)
    call check_result('triang_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = triang_loglikelihood(data(:3), &
        0.4_dp,0.0_dp,1.0_dp)
    call scifort_triang_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,1.0_dp,value,status)
    call check_result('triang_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = triang_nnlf(data(:3), &
        0.4_dp,0.0_dp,1.0_dp)
    call scifort_triang_nnlf_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,1.0_dp,value,status)
    call check_result('triang_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = triang_nnlf(data(:0), &
        0.4_dp,0.0_dp,1.0_dp)
    call scifort_triang_nnlf_f64( &
        0_c_int,data(:0), &
        0.4_dp,0.0_dp,1.0_dp,value,status)
    call check_result('triang_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = triang_nnlf(data(:3), &
        0.4_dp,0.0_dp,0.0_dp)
    call scifort_triang_nnlf_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,0.0_dp,value,status)
    call check_result('triang_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = triang_nnlf(data(:0), &
        0.4_dp,0.0_dp,0.0_dp)
    call scifort_triang_nnlf_f64( &
        0_c_int,data(:0), &
        0.4_dp,0.0_dp,0.0_dp,value,status)
    call check_result('triang_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = triang_nnlf(data(:3), &
        0.4_dp,0.0_dp,1.0_dp)
    call scifort_triang_nnlf_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,1.0_dp,value,status)
    call check_result('triang_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = triang_nnlf(data(:3), &
        0.4_dp,0.0_dp,1.0_dp)
    call scifort_triang_nnlf_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,1.0_dp,value,status)
    call check_result('triang_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genpareto_loglikelihood(data(:3), &
        0.3_dp,0.0_dp,1.0_dp)
    call scifort_genpareto_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genpareto_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genpareto_loglikelihood(data(:0), &
        0.3_dp,0.0_dp,1.0_dp)
    call scifort_genpareto_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genpareto_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genpareto_loglikelihood(data(:3), &
        0.3_dp,0.0_dp,0.0_dp)
    call scifort_genpareto_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.3_dp,0.0_dp,0.0_dp,value,status)
    call check_result('genpareto_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genpareto_loglikelihood(data(:0), &
        0.3_dp,0.0_dp,0.0_dp)
    call scifort_genpareto_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.3_dp,0.0_dp,0.0_dp,value,status)
    call check_result('genpareto_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = genpareto_loglikelihood(data(:3), &
        0.3_dp,0.0_dp,1.0_dp)
    call scifort_genpareto_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genpareto_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = genpareto_loglikelihood(data(:3), &
        0.3_dp,0.0_dp,1.0_dp)
    call scifort_genpareto_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genpareto_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genpareto_nnlf(data(:3), &
        0.3_dp,0.0_dp,1.0_dp)
    call scifort_genpareto_nnlf_f64( &
        3_c_int,data(:3), &
        0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genpareto_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genpareto_nnlf(data(:0), &
        0.3_dp,0.0_dp,1.0_dp)
    call scifort_genpareto_nnlf_f64( &
        0_c_int,data(:0), &
        0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genpareto_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genpareto_nnlf(data(:3), &
        0.3_dp,0.0_dp,0.0_dp)
    call scifort_genpareto_nnlf_f64( &
        3_c_int,data(:3), &
        0.3_dp,0.0_dp,0.0_dp,value,status)
    call check_result('genpareto_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genpareto_nnlf(data(:0), &
        0.3_dp,0.0_dp,0.0_dp)
    call scifort_genpareto_nnlf_f64( &
        0_c_int,data(:0), &
        0.3_dp,0.0_dp,0.0_dp,value,status)
    call check_result('genpareto_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = genpareto_nnlf(data(:3), &
        0.3_dp,0.0_dp,1.0_dp)
    call scifort_genpareto_nnlf_f64( &
        3_c_int,data(:3), &
        0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genpareto_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = genpareto_nnlf(data(:3), &
        0.3_dp,0.0_dp,1.0_dp)
    call scifort_genpareto_nnlf_f64( &
        3_c_int,data(:3), &
        0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genpareto_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = arcsine_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_arcsine_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('arcsine_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = arcsine_loglikelihood(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_arcsine_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('arcsine_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = arcsine_loglikelihood(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_arcsine_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('arcsine_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = arcsine_loglikelihood(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_arcsine_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('arcsine_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = arcsine_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_arcsine_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('arcsine_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = arcsine_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_arcsine_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('arcsine_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = arcsine_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_arcsine_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('arcsine_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = arcsine_nnlf(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_arcsine_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('arcsine_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = arcsine_nnlf(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_arcsine_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('arcsine_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = arcsine_nnlf(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_arcsine_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('arcsine_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = arcsine_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_arcsine_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('arcsine_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = arcsine_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_arcsine_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('arcsine_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = lomax_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_lomax_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('lomax_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = lomax_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_lomax_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('lomax_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = lomax_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_lomax_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('lomax_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = lomax_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_lomax_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('lomax_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = lomax_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_lomax_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('lomax_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = lomax_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_lomax_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('lomax_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = lomax_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_lomax_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('lomax_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = lomax_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_lomax_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('lomax_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = lomax_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_lomax_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('lomax_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = lomax_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_lomax_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('lomax_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = lomax_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_lomax_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('lomax_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = lomax_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_lomax_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('lomax_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = chi_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_chi_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('chi_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = chi_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_chi_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('chi_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = chi_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_chi_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('chi_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = chi_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_chi_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('chi_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = chi_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_chi_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('chi_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = chi_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_chi_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('chi_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = chi_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_chi_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('chi_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = chi_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_chi_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('chi_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = chi_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_chi_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('chi_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = chi_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_chi_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('chi_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = chi_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_chi_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('chi_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = chi_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_chi_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('chi_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = maxwell_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_maxwell_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('maxwell_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = maxwell_loglikelihood(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_maxwell_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('maxwell_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = maxwell_loglikelihood(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_maxwell_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('maxwell_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = maxwell_loglikelihood(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_maxwell_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('maxwell_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = maxwell_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_maxwell_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('maxwell_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = maxwell_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_maxwell_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('maxwell_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = maxwell_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_maxwell_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('maxwell_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = maxwell_nnlf(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_maxwell_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('maxwell_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = maxwell_nnlf(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_maxwell_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('maxwell_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = maxwell_nnlf(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_maxwell_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('maxwell_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = maxwell_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_maxwell_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('maxwell_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = maxwell_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_maxwell_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('maxwell_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = cosine_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_cosine_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('cosine_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = cosine_loglikelihood(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_cosine_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('cosine_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = cosine_loglikelihood(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_cosine_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('cosine_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = cosine_loglikelihood(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_cosine_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('cosine_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = cosine_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_cosine_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('cosine_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = cosine_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_cosine_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('cosine_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = cosine_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_cosine_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('cosine_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = cosine_nnlf(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_cosine_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('cosine_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = cosine_nnlf(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_cosine_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('cosine_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = cosine_nnlf(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_cosine_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('cosine_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = cosine_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_cosine_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('cosine_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = cosine_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_cosine_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('cosine_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = semicircular_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_semicircular_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('semicircular_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = semicircular_loglikelihood(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_semicircular_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('semicircular_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = semicircular_loglikelihood(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_semicircular_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('semicircular_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = semicircular_loglikelihood(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_semicircular_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('semicircular_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = semicircular_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_semicircular_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('semicircular_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = semicircular_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_semicircular_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('semicircular_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = semicircular_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_semicircular_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('semicircular_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = semicircular_nnlf(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_semicircular_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('semicircular_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = semicircular_nnlf(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_semicircular_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('semicircular_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = semicircular_nnlf(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_semicircular_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('semicircular_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = semicircular_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_semicircular_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('semicircular_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = semicircular_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_semicircular_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('semicircular_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = anglit_loglikelihood(data(:3), &
        0.0_dp,2.0_dp)
    call scifort_anglit_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,2.0_dp,value,status)
    call check_result('anglit_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = anglit_loglikelihood(data(:0), &
        0.0_dp,2.0_dp)
    call scifort_anglit_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,2.0_dp,value,status)
    call check_result('anglit_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = anglit_loglikelihood(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_anglit_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('anglit_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = anglit_loglikelihood(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_anglit_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('anglit_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = anglit_loglikelihood(data(:3), &
        0.0_dp,2.0_dp)
    call scifort_anglit_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,2.0_dp,value,status)
    call check_result('anglit_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = anglit_loglikelihood(data(:3), &
        0.0_dp,2.0_dp)
    call scifort_anglit_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,2.0_dp,value,status)
    call check_result('anglit_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = anglit_nnlf(data(:3), &
        0.0_dp,2.0_dp)
    call scifort_anglit_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,2.0_dp,value,status)
    call check_result('anglit_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = anglit_nnlf(data(:0), &
        0.0_dp,2.0_dp)
    call scifort_anglit_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,2.0_dp,value,status)
    call check_result('anglit_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = anglit_nnlf(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_anglit_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('anglit_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = anglit_nnlf(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_anglit_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('anglit_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = anglit_nnlf(data(:3), &
        0.0_dp,2.0_dp)
    call scifort_anglit_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,2.0_dp,value,status)
    call check_result('anglit_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = anglit_nnlf(data(:3), &
        0.0_dp,2.0_dp)
    call scifort_anglit_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,2.0_dp,value,status)
    call check_result('anglit_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = moyal_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_moyal_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('moyal_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = moyal_loglikelihood(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_moyal_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('moyal_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = moyal_loglikelihood(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_moyal_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('moyal_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = moyal_loglikelihood(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_moyal_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('moyal_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = moyal_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_moyal_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('moyal_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = moyal_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_moyal_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('moyal_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = moyal_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_moyal_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('moyal_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = moyal_nnlf(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_moyal_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('moyal_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = moyal_nnlf(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_moyal_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('moyal_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = moyal_nnlf(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_moyal_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('moyal_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = moyal_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_moyal_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('moyal_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = moyal_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_moyal_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('moyal_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = hypsecant_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_hypsecant_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('hypsecant_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = hypsecant_loglikelihood(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_hypsecant_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('hypsecant_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = hypsecant_loglikelihood(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_hypsecant_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('hypsecant_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = hypsecant_loglikelihood(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_hypsecant_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('hypsecant_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = hypsecant_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_hypsecant_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('hypsecant_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = hypsecant_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_hypsecant_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('hypsecant_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = hypsecant_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_hypsecant_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('hypsecant_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = hypsecant_nnlf(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_hypsecant_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('hypsecant_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = hypsecant_nnlf(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_hypsecant_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('hypsecant_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = hypsecant_nnlf(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_hypsecant_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('hypsecant_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = hypsecant_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_hypsecant_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('hypsecant_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = hypsecant_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_hypsecant_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('hypsecant_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = invgauss_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_invgauss_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('invgauss_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = invgauss_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_invgauss_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('invgauss_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = invgauss_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_invgauss_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('invgauss_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = invgauss_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_invgauss_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('invgauss_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = invgauss_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_invgauss_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('invgauss_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = invgauss_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_invgauss_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('invgauss_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = invgauss_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_invgauss_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('invgauss_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = invgauss_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_invgauss_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('invgauss_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = invgauss_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_invgauss_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('invgauss_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = invgauss_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_invgauss_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('invgauss_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = invgauss_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_invgauss_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('invgauss_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = invgauss_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_invgauss_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('invgauss_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = levy_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_levy_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('levy_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = levy_loglikelihood(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_levy_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('levy_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = levy_loglikelihood(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_levy_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('levy_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = levy_loglikelihood(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_levy_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('levy_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = levy_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_levy_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('levy_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = levy_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_levy_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('levy_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = levy_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_levy_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('levy_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = levy_nnlf(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_levy_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('levy_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = levy_nnlf(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_levy_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('levy_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = levy_nnlf(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_levy_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('levy_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = levy_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_levy_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('levy_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = levy_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_levy_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('levy_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = loglaplace_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_loglaplace_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('loglaplace_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = loglaplace_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_loglaplace_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('loglaplace_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = loglaplace_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_loglaplace_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('loglaplace_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = loglaplace_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_loglaplace_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('loglaplace_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = loglaplace_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_loglaplace_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('loglaplace_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = loglaplace_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_loglaplace_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('loglaplace_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = loglaplace_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_loglaplace_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('loglaplace_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = loglaplace_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_loglaplace_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('loglaplace_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = loglaplace_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_loglaplace_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('loglaplace_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = loglaplace_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_loglaplace_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('loglaplace_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = loglaplace_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_loglaplace_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('loglaplace_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = loglaplace_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_loglaplace_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('loglaplace_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = bradford_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_bradford_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('bradford_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = bradford_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_bradford_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('bradford_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = bradford_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_bradford_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('bradford_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = bradford_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_bradford_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('bradford_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = bradford_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_bradford_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('bradford_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = bradford_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_bradford_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('bradford_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = bradford_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_bradford_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('bradford_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = bradford_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_bradford_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('bradford_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = bradford_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_bradford_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('bradford_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = bradford_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_bradford_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('bradford_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = bradford_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_bradford_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('bradford_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = bradford_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_bradford_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('bradford_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncexpon_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncexpon_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('truncexpon_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncexpon_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncexpon_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('truncexpon_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncexpon_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_truncexpon_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('truncexpon_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncexpon_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_truncexpon_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('truncexpon_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = truncexpon_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncexpon_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('truncexpon_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = truncexpon_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncexpon_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('truncexpon_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncexpon_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncexpon_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('truncexpon_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncexpon_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncexpon_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('truncexpon_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncexpon_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_truncexpon_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('truncexpon_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncexpon_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_truncexpon_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('truncexpon_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = truncexpon_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncexpon_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('truncexpon_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = truncexpon_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncexpon_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('truncexpon_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = fisk_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_fisk_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('fisk_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = fisk_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_fisk_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('fisk_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = fisk_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_fisk_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('fisk_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = fisk_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_fisk_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('fisk_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = fisk_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_fisk_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('fisk_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = fisk_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_fisk_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('fisk_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = fisk_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_fisk_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('fisk_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = fisk_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_fisk_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('fisk_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = fisk_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_fisk_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('fisk_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = fisk_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_fisk_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('fisk_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = fisk_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_fisk_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('fisk_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = fisk_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_fisk_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('fisk_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = dweibull_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_dweibull_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('dweibull_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = dweibull_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_dweibull_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('dweibull_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = dweibull_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_dweibull_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('dweibull_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = dweibull_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_dweibull_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('dweibull_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = dweibull_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_dweibull_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('dweibull_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = dweibull_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_dweibull_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('dweibull_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = dweibull_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_dweibull_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('dweibull_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = dweibull_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_dweibull_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('dweibull_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = dweibull_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_dweibull_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('dweibull_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = dweibull_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_dweibull_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('dweibull_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = dweibull_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_dweibull_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('dweibull_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = dweibull_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_dweibull_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('dweibull_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = alpha_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_alpha_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('alpha_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = alpha_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_alpha_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('alpha_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = alpha_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_alpha_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('alpha_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = alpha_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_alpha_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('alpha_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = alpha_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_alpha_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('alpha_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = alpha_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_alpha_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('alpha_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = alpha_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_alpha_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('alpha_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = alpha_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_alpha_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('alpha_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = alpha_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_alpha_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('alpha_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = alpha_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_alpha_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('alpha_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = alpha_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_alpha_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('alpha_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = alpha_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_alpha_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('alpha_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = fatiguelife_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_fatiguelife_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('fatiguelife_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = fatiguelife_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_fatiguelife_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('fatiguelife_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = fatiguelife_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_fatiguelife_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('fatiguelife_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = fatiguelife_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_fatiguelife_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('fatiguelife_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = fatiguelife_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_fatiguelife_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('fatiguelife_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = fatiguelife_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_fatiguelife_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('fatiguelife_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = fatiguelife_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_fatiguelife_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('fatiguelife_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = fatiguelife_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_fatiguelife_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('fatiguelife_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = fatiguelife_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_fatiguelife_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('fatiguelife_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = fatiguelife_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_fatiguelife_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('fatiguelife_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = fatiguelife_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_fatiguelife_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('fatiguelife_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = fatiguelife_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_fatiguelife_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('fatiguelife_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genlogistic_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_genlogistic_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genlogistic_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genlogistic_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_genlogistic_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genlogistic_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genlogistic_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_genlogistic_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('genlogistic_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genlogistic_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_genlogistic_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('genlogistic_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = genlogistic_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_genlogistic_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genlogistic_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = genlogistic_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_genlogistic_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genlogistic_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genlogistic_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_genlogistic_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genlogistic_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genlogistic_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_genlogistic_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genlogistic_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genlogistic_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_genlogistic_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('genlogistic_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genlogistic_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_genlogistic_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('genlogistic_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = genlogistic_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_genlogistic_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genlogistic_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = genlogistic_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_genlogistic_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genlogistic_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gennorm_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_gennorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gennorm_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gennorm_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_gennorm_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gennorm_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gennorm_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_gennorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('gennorm_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gennorm_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_gennorm_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('gennorm_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = gennorm_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_gennorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gennorm_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = gennorm_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_gennorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gennorm_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gennorm_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_gennorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gennorm_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gennorm_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_gennorm_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gennorm_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gennorm_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_gennorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('gennorm_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gennorm_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_gennorm_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('gennorm_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = gennorm_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_gennorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gennorm_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = gennorm_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_gennorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gennorm_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = nakagami_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_nakagami_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('nakagami_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = nakagami_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_nakagami_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('nakagami_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = nakagami_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_nakagami_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('nakagami_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = nakagami_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_nakagami_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('nakagami_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = nakagami_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_nakagami_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('nakagami_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = nakagami_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_nakagami_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('nakagami_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = nakagami_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_nakagami_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('nakagami_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = nakagami_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_nakagami_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('nakagami_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = nakagami_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_nakagami_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('nakagami_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = nakagami_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_nakagami_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('nakagami_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = nakagami_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_nakagami_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('nakagami_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = nakagami_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_nakagami_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('nakagami_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = powernorm_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_powernorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('powernorm_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = powernorm_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_powernorm_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('powernorm_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = powernorm_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_powernorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('powernorm_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = powernorm_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_powernorm_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('powernorm_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = powernorm_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_powernorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('powernorm_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = powernorm_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_powernorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('powernorm_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = powernorm_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_powernorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('powernorm_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = powernorm_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_powernorm_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('powernorm_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = powernorm_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_powernorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('powernorm_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = powernorm_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_powernorm_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('powernorm_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = powernorm_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_powernorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('powernorm_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = powernorm_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_powernorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('powernorm_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = loggamma_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_loggamma_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('loggamma_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = loggamma_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_loggamma_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('loggamma_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = loggamma_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_loggamma_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('loggamma_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = loggamma_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_loggamma_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('loggamma_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = loggamma_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_loggamma_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('loggamma_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = loggamma_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_loggamma_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('loggamma_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = loggamma_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_loggamma_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('loggamma_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = loggamma_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_loggamma_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('loggamma_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = loggamma_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_loggamma_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('loggamma_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = loggamma_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_loggamma_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('loggamma_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = loggamma_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_loggamma_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('loggamma_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = loggamma_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_loggamma_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('loggamma_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = wald_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_wald_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('wald_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = wald_loglikelihood(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_wald_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('wald_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = wald_loglikelihood(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_wald_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('wald_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = wald_loglikelihood(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_wald_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('wald_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = wald_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_wald_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('wald_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = wald_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_wald_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('wald_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = wald_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_wald_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('wald_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = wald_nnlf(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_wald_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('wald_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = wald_nnlf(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_wald_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('wald_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = wald_nnlf(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_wald_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('wald_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = wald_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_wald_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('wald_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = wald_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_wald_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('wald_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gompertz_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_gompertz_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gompertz_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gompertz_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_gompertz_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gompertz_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gompertz_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_gompertz_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('gompertz_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gompertz_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_gompertz_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('gompertz_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = gompertz_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_gompertz_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gompertz_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = gompertz_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_gompertz_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gompertz_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gompertz_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_gompertz_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gompertz_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gompertz_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_gompertz_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gompertz_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gompertz_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_gompertz_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('gompertz_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gompertz_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_gompertz_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('gompertz_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = gompertz_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_gompertz_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gompertz_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = gompertz_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_gompertz_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gompertz_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = invweibull_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_invweibull_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('invweibull_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = invweibull_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_invweibull_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('invweibull_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = invweibull_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_invweibull_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('invweibull_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = invweibull_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_invweibull_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('invweibull_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = invweibull_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_invweibull_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('invweibull_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = invweibull_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_invweibull_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('invweibull_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = invweibull_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_invweibull_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('invweibull_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = invweibull_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_invweibull_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('invweibull_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = invweibull_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_invweibull_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('invweibull_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = invweibull_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_invweibull_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('invweibull_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = invweibull_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_invweibull_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('invweibull_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = invweibull_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_invweibull_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('invweibull_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genhalflogistic_loglikelihood(data(:3), &
        0.5_dp,0.0_dp,1.0_dp)
    call scifort_genhalflogistic_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.5_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genhalflogistic_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genhalflogistic_loglikelihood(data(:0), &
        0.5_dp,0.0_dp,1.0_dp)
    call scifort_genhalflogistic_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.5_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genhalflogistic_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genhalflogistic_loglikelihood(data(:3), &
        0.5_dp,0.0_dp,0.0_dp)
    call scifort_genhalflogistic_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.5_dp,0.0_dp,0.0_dp,value,status)
    call check_result('genhalflogistic_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genhalflogistic_loglikelihood(data(:0), &
        0.5_dp,0.0_dp,0.0_dp)
    call scifort_genhalflogistic_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.5_dp,0.0_dp,0.0_dp,value,status)
    call check_result('genhalflogistic_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = genhalflogistic_loglikelihood(data(:3), &
        0.5_dp,0.0_dp,1.0_dp)
    call scifort_genhalflogistic_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.5_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genhalflogistic_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = genhalflogistic_loglikelihood(data(:3), &
        0.5_dp,0.0_dp,1.0_dp)
    call scifort_genhalflogistic_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.5_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genhalflogistic_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genhalflogistic_nnlf(data(:3), &
        0.5_dp,0.0_dp,1.0_dp)
    call scifort_genhalflogistic_nnlf_f64( &
        3_c_int,data(:3), &
        0.5_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genhalflogistic_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genhalflogistic_nnlf(data(:0), &
        0.5_dp,0.0_dp,1.0_dp)
    call scifort_genhalflogistic_nnlf_f64( &
        0_c_int,data(:0), &
        0.5_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genhalflogistic_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genhalflogistic_nnlf(data(:3), &
        0.5_dp,0.0_dp,0.0_dp)
    call scifort_genhalflogistic_nnlf_f64( &
        3_c_int,data(:3), &
        0.5_dp,0.0_dp,0.0_dp,value,status)
    call check_result('genhalflogistic_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genhalflogistic_nnlf(data(:0), &
        0.5_dp,0.0_dp,0.0_dp)
    call scifort_genhalflogistic_nnlf_f64( &
        0_c_int,data(:0), &
        0.5_dp,0.0_dp,0.0_dp,value,status)
    call check_result('genhalflogistic_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = genhalflogistic_nnlf(data(:3), &
        0.5_dp,0.0_dp,1.0_dp)
    call scifort_genhalflogistic_nnlf_f64( &
        3_c_int,data(:3), &
        0.5_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genhalflogistic_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = genhalflogistic_nnlf(data(:3), &
        0.5_dp,0.0_dp,1.0_dp)
    call scifort_genhalflogistic_nnlf_f64( &
        3_c_int,data(:3), &
        0.5_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genhalflogistic_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponpow_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_exponpow_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('exponpow_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponpow_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_exponpow_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('exponpow_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponpow_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_exponpow_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('exponpow_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponpow_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_exponpow_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('exponpow_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = exponpow_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_exponpow_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('exponpow_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = exponpow_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_exponpow_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('exponpow_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponpow_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_exponpow_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('exponpow_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponpow_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_exponpow_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('exponpow_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponpow_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_exponpow_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('exponpow_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponpow_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_exponpow_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('exponpow_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = exponpow_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_exponpow_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('exponpow_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = exponpow_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_exponpow_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('exponpow_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponweib_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_exponweib_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('exponweib_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponweib_loglikelihood(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_exponweib_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('exponweib_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponweib_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_exponweib_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('exponweib_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponweib_loglikelihood(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_exponweib_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('exponweib_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = exponweib_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_exponweib_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('exponweib_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = exponweib_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_exponweib_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('exponweib_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponweib_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_exponweib_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('exponweib_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponweib_nnlf(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_exponweib_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('exponweib_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponweib_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_exponweib_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('exponweib_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponweib_nnlf(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_exponweib_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('exponweib_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = exponweib_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_exponweib_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('exponweib_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = exponweib_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_exponweib_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('exponweib_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = powerlognorm_loglikelihood(data(:3), &
        2.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_powerlognorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('powerlognorm_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = powerlognorm_loglikelihood(data(:0), &
        2.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_powerlognorm_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('powerlognorm_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = powerlognorm_loglikelihood(data(:3), &
        2.0_dp,1.0_dp,0.0_dp,0.0_dp)
    call scifort_powerlognorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,1.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('powerlognorm_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = powerlognorm_loglikelihood(data(:0), &
        2.0_dp,1.0_dp,0.0_dp,0.0_dp)
    call scifort_powerlognorm_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,1.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('powerlognorm_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = powerlognorm_loglikelihood(data(:3), &
        2.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_powerlognorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('powerlognorm_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = powerlognorm_loglikelihood(data(:3), &
        2.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_powerlognorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('powerlognorm_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = powerlognorm_nnlf(data(:3), &
        2.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_powerlognorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('powerlognorm_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = powerlognorm_nnlf(data(:0), &
        2.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_powerlognorm_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('powerlognorm_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = powerlognorm_nnlf(data(:3), &
        2.0_dp,1.0_dp,0.0_dp,0.0_dp)
    call scifort_powerlognorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,1.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('powerlognorm_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = powerlognorm_nnlf(data(:0), &
        2.0_dp,1.0_dp,0.0_dp,0.0_dp)
    call scifort_powerlognorm_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,1.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('powerlognorm_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = powerlognorm_nnlf(data(:3), &
        2.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_powerlognorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('powerlognorm_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = powerlognorm_nnlf(data(:3), &
        2.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_powerlognorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('powerlognorm_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = levy_l_loglikelihood(data(:3), &
        1.0_dp,1.0_dp)
    call scifort_levy_l_loglikelihood_f64( &
        3_c_int,data(:3), &
        1.0_dp,1.0_dp,value,status)
    call check_result('levy_l_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = levy_l_loglikelihood(data(:0), &
        1.0_dp,1.0_dp)
    call scifort_levy_l_loglikelihood_f64( &
        0_c_int,data(:0), &
        1.0_dp,1.0_dp,value,status)
    call check_result('levy_l_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = levy_l_loglikelihood(data(:3), &
        1.0_dp,0.0_dp)
    call scifort_levy_l_loglikelihood_f64( &
        3_c_int,data(:3), &
        1.0_dp,0.0_dp,value,status)
    call check_result('levy_l_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = levy_l_loglikelihood(data(:0), &
        1.0_dp,0.0_dp)
    call scifort_levy_l_loglikelihood_f64( &
        0_c_int,data(:0), &
        1.0_dp,0.0_dp,value,status)
    call check_result('levy_l_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = levy_l_loglikelihood(data(:3), &
        1.0_dp,1.0_dp)
    call scifort_levy_l_loglikelihood_f64( &
        3_c_int,data(:3), &
        1.0_dp,1.0_dp,value,status)
    call check_result('levy_l_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = levy_l_loglikelihood(data(:3), &
        1.0_dp,1.0_dp)
    call scifort_levy_l_loglikelihood_f64( &
        3_c_int,data(:3), &
        1.0_dp,1.0_dp,value,status)
    call check_result('levy_l_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = levy_l_nnlf(data(:3), &
        1.0_dp,1.0_dp)
    call scifort_levy_l_nnlf_f64( &
        3_c_int,data(:3), &
        1.0_dp,1.0_dp,value,status)
    call check_result('levy_l_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = levy_l_nnlf(data(:0), &
        1.0_dp,1.0_dp)
    call scifort_levy_l_nnlf_f64( &
        0_c_int,data(:0), &
        1.0_dp,1.0_dp,value,status)
    call check_result('levy_l_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = levy_l_nnlf(data(:3), &
        1.0_dp,0.0_dp)
    call scifort_levy_l_nnlf_f64( &
        3_c_int,data(:3), &
        1.0_dp,0.0_dp,value,status)
    call check_result('levy_l_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = levy_l_nnlf(data(:0), &
        1.0_dp,0.0_dp)
    call scifort_levy_l_nnlf_f64( &
        0_c_int,data(:0), &
        1.0_dp,0.0_dp,value,status)
    call check_result('levy_l_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = levy_l_nnlf(data(:3), &
        1.0_dp,1.0_dp)
    call scifort_levy_l_nnlf_f64( &
        3_c_int,data(:3), &
        1.0_dp,1.0_dp,value,status)
    call check_result('levy_l_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = levy_l_nnlf(data(:3), &
        1.0_dp,1.0_dp)
    call scifort_levy_l_nnlf_f64( &
        3_c_int,data(:3), &
        1.0_dp,1.0_dp,value,status)
    call check_result('levy_l_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = weibull_max_loglikelihood(data(:3), &
        2.0_dp,1.0_dp,1.0_dp)
    call scifort_weibull_max_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,1.0_dp,1.0_dp,value,status)
    call check_result('weibull_max_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = weibull_max_loglikelihood(data(:0), &
        2.0_dp,1.0_dp,1.0_dp)
    call scifort_weibull_max_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,1.0_dp,1.0_dp,value,status)
    call check_result('weibull_max_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = weibull_max_loglikelihood(data(:3), &
        2.0_dp,1.0_dp,0.0_dp)
    call scifort_weibull_max_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,1.0_dp,0.0_dp,value,status)
    call check_result('weibull_max_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = weibull_max_loglikelihood(data(:0), &
        2.0_dp,1.0_dp,0.0_dp)
    call scifort_weibull_max_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,1.0_dp,0.0_dp,value,status)
    call check_result('weibull_max_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = weibull_max_loglikelihood(data(:3), &
        2.0_dp,1.0_dp,1.0_dp)
    call scifort_weibull_max_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,1.0_dp,1.0_dp,value,status)
    call check_result('weibull_max_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = weibull_max_loglikelihood(data(:3), &
        2.0_dp,1.0_dp,1.0_dp)
    call scifort_weibull_max_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,1.0_dp,1.0_dp,value,status)
    call check_result('weibull_max_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = weibull_max_nnlf(data(:3), &
        2.0_dp,1.0_dp,1.0_dp)
    call scifort_weibull_max_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,1.0_dp,1.0_dp,value,status)
    call check_result('weibull_max_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = weibull_max_nnlf(data(:0), &
        2.0_dp,1.0_dp,1.0_dp)
    call scifort_weibull_max_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,1.0_dp,1.0_dp,value,status)
    call check_result('weibull_max_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = weibull_max_nnlf(data(:3), &
        2.0_dp,1.0_dp,0.0_dp)
    call scifort_weibull_max_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,1.0_dp,0.0_dp,value,status)
    call check_result('weibull_max_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = weibull_max_nnlf(data(:0), &
        2.0_dp,1.0_dp,0.0_dp)
    call scifort_weibull_max_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,1.0_dp,0.0_dp,value,status)
    call check_result('weibull_max_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = weibull_max_nnlf(data(:3), &
        2.0_dp,1.0_dp,1.0_dp)
    call scifort_weibull_max_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,1.0_dp,1.0_dp,value,status)
    call check_result('weibull_max_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = weibull_max_nnlf(data(:3), &
        2.0_dp,1.0_dp,1.0_dp)
    call scifort_weibull_max_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,1.0_dp,1.0_dp,value,status)
    call check_result('weibull_max_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rdist_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_rdist_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('rdist_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rdist_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_rdist_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('rdist_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rdist_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_rdist_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('rdist_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rdist_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_rdist_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('rdist_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = rdist_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_rdist_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('rdist_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = rdist_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_rdist_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('rdist_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rdist_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_rdist_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('rdist_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rdist_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_rdist_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('rdist_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rdist_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_rdist_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('rdist_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rdist_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_rdist_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('rdist_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = rdist_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_rdist_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('rdist_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = rdist_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_rdist_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('rdist_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = skewcauchy_loglikelihood(data(:3), &
        0.3_dp,0.0_dp,1.0_dp)
    call scifort_skewcauchy_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('skewcauchy_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = skewcauchy_loglikelihood(data(:0), &
        0.3_dp,0.0_dp,1.0_dp)
    call scifort_skewcauchy_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('skewcauchy_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = skewcauchy_loglikelihood(data(:3), &
        0.3_dp,0.0_dp,0.0_dp)
    call scifort_skewcauchy_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.3_dp,0.0_dp,0.0_dp,value,status)
    call check_result('skewcauchy_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = skewcauchy_loglikelihood(data(:0), &
        0.3_dp,0.0_dp,0.0_dp)
    call scifort_skewcauchy_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.3_dp,0.0_dp,0.0_dp,value,status)
    call check_result('skewcauchy_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = skewcauchy_loglikelihood(data(:3), &
        0.3_dp,0.0_dp,1.0_dp)
    call scifort_skewcauchy_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('skewcauchy_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = skewcauchy_loglikelihood(data(:3), &
        0.3_dp,0.0_dp,1.0_dp)
    call scifort_skewcauchy_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('skewcauchy_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = skewcauchy_nnlf(data(:3), &
        0.3_dp,0.0_dp,1.0_dp)
    call scifort_skewcauchy_nnlf_f64( &
        3_c_int,data(:3), &
        0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('skewcauchy_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = skewcauchy_nnlf(data(:0), &
        0.3_dp,0.0_dp,1.0_dp)
    call scifort_skewcauchy_nnlf_f64( &
        0_c_int,data(:0), &
        0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('skewcauchy_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = skewcauchy_nnlf(data(:3), &
        0.3_dp,0.0_dp,0.0_dp)
    call scifort_skewcauchy_nnlf_f64( &
        3_c_int,data(:3), &
        0.3_dp,0.0_dp,0.0_dp,value,status)
    call check_result('skewcauchy_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = skewcauchy_nnlf(data(:0), &
        0.3_dp,0.0_dp,0.0_dp)
    call scifort_skewcauchy_nnlf_f64( &
        0_c_int,data(:0), &
        0.3_dp,0.0_dp,0.0_dp,value,status)
    call check_result('skewcauchy_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = skewcauchy_nnlf(data(:3), &
        0.3_dp,0.0_dp,1.0_dp)
    call scifort_skewcauchy_nnlf_f64( &
        3_c_int,data(:3), &
        0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('skewcauchy_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = skewcauchy_nnlf(data(:3), &
        0.3_dp,0.0_dp,1.0_dp)
    call scifort_skewcauchy_nnlf_f64( &
        3_c_int,data(:3), &
        0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('skewcauchy_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = dgamma_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_dgamma_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('dgamma_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = dgamma_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_dgamma_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('dgamma_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = dgamma_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_dgamma_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('dgamma_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = dgamma_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_dgamma_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('dgamma_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = dgamma_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_dgamma_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('dgamma_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = dgamma_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_dgamma_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('dgamma_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = dgamma_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_dgamma_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('dgamma_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = dgamma_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_dgamma_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('dgamma_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = dgamma_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_dgamma_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('dgamma_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = dgamma_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_dgamma_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('dgamma_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = dgamma_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_dgamma_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('dgamma_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = dgamma_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_dgamma_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('dgamma_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = laplace_asymmetric_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_laplace_asymmetric_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('laplace_asymmetric_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = laplace_asymmetric_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_laplace_asymmetric_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('laplace_asymmetric_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = laplace_asymmetric_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_laplace_asymmetric_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('laplace_asymmetric_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = laplace_asymmetric_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_laplace_asymmetric_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('laplace_asymmetric_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = laplace_asymmetric_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_laplace_asymmetric_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('laplace_asymmetric_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = laplace_asymmetric_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_laplace_asymmetric_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('laplace_asymmetric_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = laplace_asymmetric_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_laplace_asymmetric_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('laplace_asymmetric_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = laplace_asymmetric_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_laplace_asymmetric_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('laplace_asymmetric_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = laplace_asymmetric_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_laplace_asymmetric_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('laplace_asymmetric_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = laplace_asymmetric_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_laplace_asymmetric_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('laplace_asymmetric_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = laplace_asymmetric_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_laplace_asymmetric_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('laplace_asymmetric_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = laplace_asymmetric_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_laplace_asymmetric_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('laplace_asymmetric_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncnorm_loglikelihood(data(:3), &
        -1.0_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncnorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        -1.0_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('truncnorm_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncnorm_loglikelihood(data(:0), &
        -1.0_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncnorm_loglikelihood_f64( &
        0_c_int,data(:0), &
        -1.0_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('truncnorm_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncnorm_loglikelihood(data(:3), &
        -1.0_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_truncnorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        -1.0_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('truncnorm_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncnorm_loglikelihood(data(:0), &
        -1.0_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_truncnorm_loglikelihood_f64( &
        0_c_int,data(:0), &
        -1.0_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('truncnorm_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = truncnorm_loglikelihood(data(:3), &
        -1.0_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncnorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        -1.0_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('truncnorm_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = truncnorm_loglikelihood(data(:3), &
        -1.0_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncnorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        -1.0_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('truncnorm_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncnorm_nnlf(data(:3), &
        -1.0_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncnorm_nnlf_f64( &
        3_c_int,data(:3), &
        -1.0_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('truncnorm_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncnorm_nnlf(data(:0), &
        -1.0_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncnorm_nnlf_f64( &
        0_c_int,data(:0), &
        -1.0_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('truncnorm_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncnorm_nnlf(data(:3), &
        -1.0_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_truncnorm_nnlf_f64( &
        3_c_int,data(:3), &
        -1.0_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('truncnorm_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncnorm_nnlf(data(:0), &
        -1.0_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_truncnorm_nnlf_f64( &
        0_c_int,data(:0), &
        -1.0_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('truncnorm_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = truncnorm_nnlf(data(:3), &
        -1.0_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncnorm_nnlf_f64( &
        3_c_int,data(:3), &
        -1.0_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('truncnorm_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = truncnorm_nnlf(data(:3), &
        -1.0_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncnorm_nnlf_f64( &
        3_c_int,data(:3), &
        -1.0_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('truncnorm_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = loguniform_loglikelihood(data(:3), &
        0.05_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_loguniform_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.05_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('loguniform_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = loguniform_loglikelihood(data(:0), &
        0.05_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_loguniform_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.05_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('loguniform_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = loguniform_loglikelihood(data(:3), &
        0.05_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_loguniform_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.05_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('loguniform_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = loguniform_loglikelihood(data(:0), &
        0.05_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_loguniform_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.05_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('loguniform_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = loguniform_loglikelihood(data(:3), &
        0.05_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_loguniform_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.05_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('loguniform_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = loguniform_loglikelihood(data(:3), &
        0.05_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_loguniform_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.05_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('loguniform_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = loguniform_nnlf(data(:3), &
        0.05_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_loguniform_nnlf_f64( &
        3_c_int,data(:3), &
        0.05_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('loguniform_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = loguniform_nnlf(data(:0), &
        0.05_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_loguniform_nnlf_f64( &
        0_c_int,data(:0), &
        0.05_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('loguniform_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = loguniform_nnlf(data(:3), &
        0.05_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_loguniform_nnlf_f64( &
        3_c_int,data(:3), &
        0.05_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('loguniform_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = loguniform_nnlf(data(:0), &
        0.05_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_loguniform_nnlf_f64( &
        0_c_int,data(:0), &
        0.05_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('loguniform_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = loguniform_nnlf(data(:3), &
        0.05_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_loguniform_nnlf_f64( &
        3_c_int,data(:3), &
        0.05_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('loguniform_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = loguniform_nnlf(data(:3), &
        0.05_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_loguniform_nnlf_f64( &
        3_c_int,data(:3), &
        0.05_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('loguniform_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = foldnorm_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_foldnorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('foldnorm_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = foldnorm_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_foldnorm_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('foldnorm_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = foldnorm_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_foldnorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('foldnorm_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = foldnorm_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_foldnorm_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('foldnorm_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = foldnorm_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_foldnorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('foldnorm_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = foldnorm_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_foldnorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('foldnorm_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = foldnorm_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_foldnorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('foldnorm_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = foldnorm_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_foldnorm_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('foldnorm_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = foldnorm_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_foldnorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('foldnorm_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = foldnorm_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_foldnorm_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('foldnorm_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = foldnorm_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_foldnorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('foldnorm_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = foldnorm_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_foldnorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('foldnorm_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = foldcauchy_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_foldcauchy_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('foldcauchy_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = foldcauchy_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_foldcauchy_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('foldcauchy_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = foldcauchy_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_foldcauchy_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('foldcauchy_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = foldcauchy_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_foldcauchy_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('foldcauchy_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = foldcauchy_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_foldcauchy_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('foldcauchy_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = foldcauchy_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_foldcauchy_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('foldcauchy_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = foldcauchy_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_foldcauchy_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('foldcauchy_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = foldcauchy_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_foldcauchy_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('foldcauchy_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = foldcauchy_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_foldcauchy_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('foldcauchy_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = foldcauchy_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_foldcauchy_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('foldcauchy_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = foldcauchy_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_foldcauchy_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('foldcauchy_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = foldcauchy_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_foldcauchy_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('foldcauchy_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = recipinvgauss_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_recipinvgauss_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('recipinvgauss_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = recipinvgauss_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_recipinvgauss_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('recipinvgauss_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = recipinvgauss_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_recipinvgauss_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('recipinvgauss_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = recipinvgauss_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_recipinvgauss_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('recipinvgauss_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = recipinvgauss_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_recipinvgauss_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('recipinvgauss_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = recipinvgauss_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_recipinvgauss_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('recipinvgauss_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = recipinvgauss_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_recipinvgauss_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('recipinvgauss_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = recipinvgauss_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_recipinvgauss_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('recipinvgauss_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = recipinvgauss_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_recipinvgauss_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('recipinvgauss_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = recipinvgauss_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_recipinvgauss_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('recipinvgauss_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = recipinvgauss_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_recipinvgauss_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('recipinvgauss_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = recipinvgauss_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_recipinvgauss_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('recipinvgauss_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncpareto_loglikelihood(data(:3), &
        2.0_dp,4.0_dp,-1.0_dp,0.5_dp)
    call scifort_truncpareto_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,4.0_dp,-1.0_dp,0.5_dp,value,status)
    call check_result('truncpareto_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncpareto_loglikelihood(data(:0), &
        2.0_dp,4.0_dp,-1.0_dp,0.5_dp)
    call scifort_truncpareto_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,4.0_dp,-1.0_dp,0.5_dp,value,status)
    call check_result('truncpareto_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncpareto_loglikelihood(data(:3), &
        2.0_dp,4.0_dp,-1.0_dp,0.0_dp)
    call scifort_truncpareto_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,4.0_dp,-1.0_dp,0.0_dp,value,status)
    call check_result('truncpareto_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncpareto_loglikelihood(data(:0), &
        2.0_dp,4.0_dp,-1.0_dp,0.0_dp)
    call scifort_truncpareto_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,4.0_dp,-1.0_dp,0.0_dp,value,status)
    call check_result('truncpareto_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = truncpareto_loglikelihood(data(:3), &
        2.0_dp,4.0_dp,-1.0_dp,0.5_dp)
    call scifort_truncpareto_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,4.0_dp,-1.0_dp,0.5_dp,value,status)
    call check_result('truncpareto_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = truncpareto_loglikelihood(data(:3), &
        2.0_dp,4.0_dp,-1.0_dp,0.5_dp)
    call scifort_truncpareto_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,4.0_dp,-1.0_dp,0.5_dp,value,status)
    call check_result('truncpareto_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncpareto_nnlf(data(:3), &
        2.0_dp,4.0_dp,-1.0_dp,0.5_dp)
    call scifort_truncpareto_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,4.0_dp,-1.0_dp,0.5_dp,value,status)
    call check_result('truncpareto_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncpareto_nnlf(data(:0), &
        2.0_dp,4.0_dp,-1.0_dp,0.5_dp)
    call scifort_truncpareto_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,4.0_dp,-1.0_dp,0.5_dp,value,status)
    call check_result('truncpareto_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncpareto_nnlf(data(:3), &
        2.0_dp,4.0_dp,-1.0_dp,0.0_dp)
    call scifort_truncpareto_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,4.0_dp,-1.0_dp,0.0_dp,value,status)
    call check_result('truncpareto_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncpareto_nnlf(data(:0), &
        2.0_dp,4.0_dp,-1.0_dp,0.0_dp)
    call scifort_truncpareto_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,4.0_dp,-1.0_dp,0.0_dp,value,status)
    call check_result('truncpareto_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = truncpareto_nnlf(data(:3), &
        2.0_dp,4.0_dp,-1.0_dp,0.5_dp)
    call scifort_truncpareto_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,4.0_dp,-1.0_dp,0.5_dp,value,status)
    call check_result('truncpareto_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = truncpareto_nnlf(data(:3), &
        2.0_dp,4.0_dp,-1.0_dp,0.5_dp)
    call scifort_truncpareto_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,4.0_dp,-1.0_dp,0.5_dp,value,status)
    call check_result('truncpareto_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponnorm_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_exponnorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('exponnorm_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponnorm_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_exponnorm_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('exponnorm_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponnorm_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_exponnorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('exponnorm_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponnorm_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_exponnorm_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('exponnorm_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = exponnorm_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_exponnorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('exponnorm_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = exponnorm_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_exponnorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('exponnorm_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponnorm_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_exponnorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('exponnorm_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponnorm_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_exponnorm_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('exponnorm_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponnorm_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_exponnorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('exponnorm_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = exponnorm_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_exponnorm_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('exponnorm_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = exponnorm_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_exponnorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('exponnorm_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = exponnorm_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_exponnorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('exponnorm_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = johnsonsb_loglikelihood(data(:3), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_johnsonsb_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('johnsonsb_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = johnsonsb_loglikelihood(data(:0), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_johnsonsb_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('johnsonsb_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = johnsonsb_loglikelihood(data(:3), &
        0.3_dp,1.0_dp,0.0_dp,0.0_dp)
    call scifort_johnsonsb_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.3_dp,1.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('johnsonsb_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = johnsonsb_loglikelihood(data(:0), &
        0.3_dp,1.0_dp,0.0_dp,0.0_dp)
    call scifort_johnsonsb_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.3_dp,1.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('johnsonsb_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = johnsonsb_loglikelihood(data(:3), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_johnsonsb_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('johnsonsb_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = johnsonsb_loglikelihood(data(:3), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_johnsonsb_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('johnsonsb_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = johnsonsb_nnlf(data(:3), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_johnsonsb_nnlf_f64( &
        3_c_int,data(:3), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('johnsonsb_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = johnsonsb_nnlf(data(:0), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_johnsonsb_nnlf_f64( &
        0_c_int,data(:0), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('johnsonsb_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = johnsonsb_nnlf(data(:3), &
        0.3_dp,1.0_dp,0.0_dp,0.0_dp)
    call scifort_johnsonsb_nnlf_f64( &
        3_c_int,data(:3), &
        0.3_dp,1.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('johnsonsb_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = johnsonsb_nnlf(data(:0), &
        0.3_dp,1.0_dp,0.0_dp,0.0_dp)
    call scifort_johnsonsb_nnlf_f64( &
        0_c_int,data(:0), &
        0.3_dp,1.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('johnsonsb_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = johnsonsb_nnlf(data(:3), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_johnsonsb_nnlf_f64( &
        3_c_int,data(:3), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('johnsonsb_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = johnsonsb_nnlf(data(:3), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_johnsonsb_nnlf_f64( &
        3_c_int,data(:3), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('johnsonsb_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = johnsonsu_loglikelihood(data(:3), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_johnsonsu_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('johnsonsu_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = johnsonsu_loglikelihood(data(:0), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_johnsonsu_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('johnsonsu_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = johnsonsu_loglikelihood(data(:3), &
        0.3_dp,1.0_dp,0.0_dp,0.0_dp)
    call scifort_johnsonsu_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.3_dp,1.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('johnsonsu_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = johnsonsu_loglikelihood(data(:0), &
        0.3_dp,1.0_dp,0.0_dp,0.0_dp)
    call scifort_johnsonsu_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.3_dp,1.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('johnsonsu_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = johnsonsu_loglikelihood(data(:3), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_johnsonsu_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('johnsonsu_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = johnsonsu_loglikelihood(data(:3), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_johnsonsu_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('johnsonsu_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = johnsonsu_nnlf(data(:3), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_johnsonsu_nnlf_f64( &
        3_c_int,data(:3), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('johnsonsu_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = johnsonsu_nnlf(data(:0), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_johnsonsu_nnlf_f64( &
        0_c_int,data(:0), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('johnsonsu_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = johnsonsu_nnlf(data(:3), &
        0.3_dp,1.0_dp,0.0_dp,0.0_dp)
    call scifort_johnsonsu_nnlf_f64( &
        3_c_int,data(:3), &
        0.3_dp,1.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('johnsonsu_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = johnsonsu_nnlf(data(:0), &
        0.3_dp,1.0_dp,0.0_dp,0.0_dp)
    call scifort_johnsonsu_nnlf_f64( &
        0_c_int,data(:0), &
        0.3_dp,1.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('johnsonsu_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = johnsonsu_nnlf(data(:3), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_johnsonsu_nnlf_f64( &
        3_c_int,data(:3), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('johnsonsu_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = johnsonsu_nnlf(data(:3), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_johnsonsu_nnlf_f64( &
        3_c_int,data(:3), &
        0.3_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('johnsonsu_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = trapezoid_loglikelihood(data(:3), &
        0.2_dp,0.7_dp,0.0_dp,1.0_dp)
    call scifort_trapezoid_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.2_dp,0.7_dp,0.0_dp,1.0_dp,value,status)
    call check_result('trapezoid_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = trapezoid_loglikelihood(data(:0), &
        0.2_dp,0.7_dp,0.0_dp,1.0_dp)
    call scifort_trapezoid_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.2_dp,0.7_dp,0.0_dp,1.0_dp,value,status)
    call check_result('trapezoid_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = trapezoid_loglikelihood(data(:3), &
        0.2_dp,0.7_dp,0.0_dp,0.0_dp)
    call scifort_trapezoid_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.2_dp,0.7_dp,0.0_dp,0.0_dp,value,status)
    call check_result('trapezoid_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = trapezoid_loglikelihood(data(:0), &
        0.2_dp,0.7_dp,0.0_dp,0.0_dp)
    call scifort_trapezoid_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.2_dp,0.7_dp,0.0_dp,0.0_dp,value,status)
    call check_result('trapezoid_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = trapezoid_loglikelihood(data(:3), &
        0.2_dp,0.7_dp,0.0_dp,1.0_dp)
    call scifort_trapezoid_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.2_dp,0.7_dp,0.0_dp,1.0_dp,value,status)
    call check_result('trapezoid_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = trapezoid_loglikelihood(data(:3), &
        0.2_dp,0.7_dp,0.0_dp,1.0_dp)
    call scifort_trapezoid_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.2_dp,0.7_dp,0.0_dp,1.0_dp,value,status)
    call check_result('trapezoid_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = trapezoid_nnlf(data(:3), &
        0.2_dp,0.7_dp,0.0_dp,1.0_dp)
    call scifort_trapezoid_nnlf_f64( &
        3_c_int,data(:3), &
        0.2_dp,0.7_dp,0.0_dp,1.0_dp,value,status)
    call check_result('trapezoid_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = trapezoid_nnlf(data(:0), &
        0.2_dp,0.7_dp,0.0_dp,1.0_dp)
    call scifort_trapezoid_nnlf_f64( &
        0_c_int,data(:0), &
        0.2_dp,0.7_dp,0.0_dp,1.0_dp,value,status)
    call check_result('trapezoid_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = trapezoid_nnlf(data(:3), &
        0.2_dp,0.7_dp,0.0_dp,0.0_dp)
    call scifort_trapezoid_nnlf_f64( &
        3_c_int,data(:3), &
        0.2_dp,0.7_dp,0.0_dp,0.0_dp,value,status)
    call check_result('trapezoid_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = trapezoid_nnlf(data(:0), &
        0.2_dp,0.7_dp,0.0_dp,0.0_dp)
    call scifort_trapezoid_nnlf_f64( &
        0_c_int,data(:0), &
        0.2_dp,0.7_dp,0.0_dp,0.0_dp,value,status)
    call check_result('trapezoid_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = trapezoid_nnlf(data(:3), &
        0.2_dp,0.7_dp,0.0_dp,1.0_dp)
    call scifort_trapezoid_nnlf_f64( &
        3_c_int,data(:3), &
        0.2_dp,0.7_dp,0.0_dp,1.0_dp,value,status)
    call check_result('trapezoid_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = trapezoid_nnlf(data(:3), &
        0.2_dp,0.7_dp,0.0_dp,1.0_dp)
    call scifort_trapezoid_nnlf_f64( &
        3_c_int,data(:3), &
        0.2_dp,0.7_dp,0.0_dp,1.0_dp,value,status)
    call check_result('trapezoid_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = mielke_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_mielke_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('mielke_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = mielke_loglikelihood(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_mielke_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('mielke_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = mielke_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_mielke_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('mielke_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = mielke_loglikelihood(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_mielke_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('mielke_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = mielke_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_mielke_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('mielke_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = mielke_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_mielke_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('mielke_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = mielke_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_mielke_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('mielke_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = mielke_nnlf(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_mielke_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('mielke_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = mielke_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_mielke_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('mielke_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = mielke_nnlf(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_mielke_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('mielke_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = mielke_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_mielke_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('mielke_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = mielke_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_mielke_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('mielke_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gibrat_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_gibrat_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('gibrat_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gibrat_loglikelihood(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_gibrat_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('gibrat_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gibrat_loglikelihood(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_gibrat_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('gibrat_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gibrat_loglikelihood(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_gibrat_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('gibrat_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = gibrat_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_gibrat_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('gibrat_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = gibrat_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_gibrat_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('gibrat_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gibrat_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_gibrat_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('gibrat_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gibrat_nnlf(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_gibrat_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('gibrat_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gibrat_nnlf(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_gibrat_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('gibrat_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gibrat_nnlf(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_gibrat_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('gibrat_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = gibrat_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_gibrat_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('gibrat_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = gibrat_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_gibrat_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('gibrat_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = wrapcauchy_loglikelihood(data(:3), &
        0.4_dp,0.0_dp,1.0_dp)
    call scifort_wrapcauchy_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,1.0_dp,value,status)
    call check_result('wrapcauchy_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = wrapcauchy_loglikelihood(data(:0), &
        0.4_dp,0.0_dp,1.0_dp)
    call scifort_wrapcauchy_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.4_dp,0.0_dp,1.0_dp,value,status)
    call check_result('wrapcauchy_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = wrapcauchy_loglikelihood(data(:3), &
        0.4_dp,0.0_dp,0.0_dp)
    call scifort_wrapcauchy_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,0.0_dp,value,status)
    call check_result('wrapcauchy_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = wrapcauchy_loglikelihood(data(:0), &
        0.4_dp,0.0_dp,0.0_dp)
    call scifort_wrapcauchy_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.4_dp,0.0_dp,0.0_dp,value,status)
    call check_result('wrapcauchy_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = wrapcauchy_loglikelihood(data(:3), &
        0.4_dp,0.0_dp,1.0_dp)
    call scifort_wrapcauchy_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,1.0_dp,value,status)
    call check_result('wrapcauchy_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = wrapcauchy_loglikelihood(data(:3), &
        0.4_dp,0.0_dp,1.0_dp)
    call scifort_wrapcauchy_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,1.0_dp,value,status)
    call check_result('wrapcauchy_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = wrapcauchy_nnlf(data(:3), &
        0.4_dp,0.0_dp,1.0_dp)
    call scifort_wrapcauchy_nnlf_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,1.0_dp,value,status)
    call check_result('wrapcauchy_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = wrapcauchy_nnlf(data(:0), &
        0.4_dp,0.0_dp,1.0_dp)
    call scifort_wrapcauchy_nnlf_f64( &
        0_c_int,data(:0), &
        0.4_dp,0.0_dp,1.0_dp,value,status)
    call check_result('wrapcauchy_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = wrapcauchy_nnlf(data(:3), &
        0.4_dp,0.0_dp,0.0_dp)
    call scifort_wrapcauchy_nnlf_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,0.0_dp,value,status)
    call check_result('wrapcauchy_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = wrapcauchy_nnlf(data(:0), &
        0.4_dp,0.0_dp,0.0_dp)
    call scifort_wrapcauchy_nnlf_f64( &
        0_c_int,data(:0), &
        0.4_dp,0.0_dp,0.0_dp,value,status)
    call check_result('wrapcauchy_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = wrapcauchy_nnlf(data(:3), &
        0.4_dp,0.0_dp,1.0_dp)
    call scifort_wrapcauchy_nnlf_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,1.0_dp,value,status)
    call check_result('wrapcauchy_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = wrapcauchy_nnlf(data(:3), &
        0.4_dp,0.0_dp,1.0_dp)
    call scifort_wrapcauchy_nnlf_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,1.0_dp,value,status)
    call check_result('wrapcauchy_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genextreme_loglikelihood(data(:3), &
        0.2_dp,0.0_dp,1.0_dp)
    call scifort_genextreme_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.2_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genextreme_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genextreme_loglikelihood(data(:0), &
        0.2_dp,0.0_dp,1.0_dp)
    call scifort_genextreme_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.2_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genextreme_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genextreme_loglikelihood(data(:3), &
        0.2_dp,0.0_dp,0.0_dp)
    call scifort_genextreme_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.2_dp,0.0_dp,0.0_dp,value,status)
    call check_result('genextreme_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genextreme_loglikelihood(data(:0), &
        0.2_dp,0.0_dp,0.0_dp)
    call scifort_genextreme_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.2_dp,0.0_dp,0.0_dp,value,status)
    call check_result('genextreme_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = genextreme_loglikelihood(data(:3), &
        0.2_dp,0.0_dp,1.0_dp)
    call scifort_genextreme_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.2_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genextreme_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = genextreme_loglikelihood(data(:3), &
        0.2_dp,0.0_dp,1.0_dp)
    call scifort_genextreme_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.2_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genextreme_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genextreme_nnlf(data(:3), &
        0.2_dp,0.0_dp,1.0_dp)
    call scifort_genextreme_nnlf_f64( &
        3_c_int,data(:3), &
        0.2_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genextreme_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genextreme_nnlf(data(:0), &
        0.2_dp,0.0_dp,1.0_dp)
    call scifort_genextreme_nnlf_f64( &
        0_c_int,data(:0), &
        0.2_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genextreme_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genextreme_nnlf(data(:3), &
        0.2_dp,0.0_dp,0.0_dp)
    call scifort_genextreme_nnlf_f64( &
        3_c_int,data(:3), &
        0.2_dp,0.0_dp,0.0_dp,value,status)
    call check_result('genextreme_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genextreme_nnlf(data(:0), &
        0.2_dp,0.0_dp,0.0_dp)
    call scifort_genextreme_nnlf_f64( &
        0_c_int,data(:0), &
        0.2_dp,0.0_dp,0.0_dp,value,status)
    call check_result('genextreme_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = genextreme_nnlf(data(:3), &
        0.2_dp,0.0_dp,1.0_dp)
    call scifort_genextreme_nnlf_f64( &
        3_c_int,data(:3), &
        0.2_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genextreme_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = genextreme_nnlf(data(:3), &
        0.2_dp,0.0_dp,1.0_dp)
    call scifort_genextreme_nnlf_f64( &
        3_c_int,data(:3), &
        0.2_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genextreme_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kappa3_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_kappa3_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('kappa3_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kappa3_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_kappa3_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('kappa3_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kappa3_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_kappa3_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('kappa3_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kappa3_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_kappa3_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('kappa3_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = kappa3_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_kappa3_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('kappa3_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = kappa3_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_kappa3_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('kappa3_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kappa3_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_kappa3_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('kappa3_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kappa3_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_kappa3_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('kappa3_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kappa3_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_kappa3_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('kappa3_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kappa3_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_kappa3_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('kappa3_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = kappa3_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_kappa3_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('kappa3_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = kappa3_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_kappa3_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('kappa3_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kappa4_loglikelihood(data(:3), &
        0.5_dp,0.2_dp,0.0_dp,1.0_dp)
    call scifort_kappa4_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.5_dp,0.2_dp,0.0_dp,1.0_dp,value,status)
    call check_result('kappa4_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kappa4_loglikelihood(data(:0), &
        0.5_dp,0.2_dp,0.0_dp,1.0_dp)
    call scifort_kappa4_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.5_dp,0.2_dp,0.0_dp,1.0_dp,value,status)
    call check_result('kappa4_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kappa4_loglikelihood(data(:3), &
        0.5_dp,0.2_dp,0.0_dp,0.0_dp)
    call scifort_kappa4_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.5_dp,0.2_dp,0.0_dp,0.0_dp,value,status)
    call check_result('kappa4_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kappa4_loglikelihood(data(:0), &
        0.5_dp,0.2_dp,0.0_dp,0.0_dp)
    call scifort_kappa4_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.5_dp,0.2_dp,0.0_dp,0.0_dp,value,status)
    call check_result('kappa4_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = kappa4_loglikelihood(data(:3), &
        0.5_dp,0.2_dp,0.0_dp,1.0_dp)
    call scifort_kappa4_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.5_dp,0.2_dp,0.0_dp,1.0_dp,value,status)
    call check_result('kappa4_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = kappa4_loglikelihood(data(:3), &
        0.5_dp,0.2_dp,0.0_dp,1.0_dp)
    call scifort_kappa4_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.5_dp,0.2_dp,0.0_dp,1.0_dp,value,status)
    call check_result('kappa4_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kappa4_nnlf(data(:3), &
        0.5_dp,0.2_dp,0.0_dp,1.0_dp)
    call scifort_kappa4_nnlf_f64( &
        3_c_int,data(:3), &
        0.5_dp,0.2_dp,0.0_dp,1.0_dp,value,status)
    call check_result('kappa4_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kappa4_nnlf(data(:0), &
        0.5_dp,0.2_dp,0.0_dp,1.0_dp)
    call scifort_kappa4_nnlf_f64( &
        0_c_int,data(:0), &
        0.5_dp,0.2_dp,0.0_dp,1.0_dp,value,status)
    call check_result('kappa4_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kappa4_nnlf(data(:3), &
        0.5_dp,0.2_dp,0.0_dp,0.0_dp)
    call scifort_kappa4_nnlf_f64( &
        3_c_int,data(:3), &
        0.5_dp,0.2_dp,0.0_dp,0.0_dp,value,status)
    call check_result('kappa4_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kappa4_nnlf(data(:0), &
        0.5_dp,0.2_dp,0.0_dp,0.0_dp)
    call scifort_kappa4_nnlf_f64( &
        0_c_int,data(:0), &
        0.5_dp,0.2_dp,0.0_dp,0.0_dp,value,status)
    call check_result('kappa4_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = kappa4_nnlf(data(:3), &
        0.5_dp,0.2_dp,0.0_dp,1.0_dp)
    call scifort_kappa4_nnlf_f64( &
        3_c_int,data(:3), &
        0.5_dp,0.2_dp,0.0_dp,1.0_dp,value,status)
    call check_result('kappa4_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = kappa4_nnlf(data(:3), &
        0.5_dp,0.2_dp,0.0_dp,1.0_dp)
    call scifort_kappa4_nnlf_f64( &
        3_c_int,data(:3), &
        0.5_dp,0.2_dp,0.0_dp,1.0_dp,value,status)
    call check_result('kappa4_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncweibull_min_loglikelihood(data(:3), &
        2.0_dp,0.05_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncweibull_min_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.05_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('truncweibull_min_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncweibull_min_loglikelihood(data(:0), &
        2.0_dp,0.05_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncweibull_min_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.05_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('truncweibull_min_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncweibull_min_loglikelihood(data(:3), &
        2.0_dp,0.05_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_truncweibull_min_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.05_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('truncweibull_min_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncweibull_min_loglikelihood(data(:0), &
        2.0_dp,0.05_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_truncweibull_min_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.05_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('truncweibull_min_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = truncweibull_min_loglikelihood(data(:3), &
        2.0_dp,0.05_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncweibull_min_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.05_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('truncweibull_min_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = truncweibull_min_loglikelihood(data(:3), &
        2.0_dp,0.05_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncweibull_min_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.05_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('truncweibull_min_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncweibull_min_nnlf(data(:3), &
        2.0_dp,0.05_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncweibull_min_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.05_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('truncweibull_min_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncweibull_min_nnlf(data(:0), &
        2.0_dp,0.05_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncweibull_min_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.05_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('truncweibull_min_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncweibull_min_nnlf(data(:3), &
        2.0_dp,0.05_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_truncweibull_min_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.05_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('truncweibull_min_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = truncweibull_min_nnlf(data(:0), &
        2.0_dp,0.05_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_truncweibull_min_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.05_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('truncweibull_min_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = truncweibull_min_nnlf(data(:3), &
        2.0_dp,0.05_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncweibull_min_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.05_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('truncweibull_min_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = truncweibull_min_nnlf(data(:3), &
        2.0_dp,0.05_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncweibull_min_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.05_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('truncweibull_min_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gengamma_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_gengamma_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gengamma_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gengamma_loglikelihood(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_gengamma_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gengamma_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gengamma_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_gengamma_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('gengamma_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gengamma_loglikelihood(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_gengamma_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('gengamma_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = gengamma_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_gengamma_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gengamma_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = gengamma_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_gengamma_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gengamma_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gengamma_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_gengamma_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gengamma_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gengamma_nnlf(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_gengamma_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gengamma_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gengamma_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_gengamma_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('gengamma_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gengamma_nnlf(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_gengamma_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('gengamma_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = gengamma_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_gengamma_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gengamma_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = gengamma_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_gengamma_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gengamma_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halfgennorm_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_halfgennorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('halfgennorm_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halfgennorm_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_halfgennorm_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('halfgennorm_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halfgennorm_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_halfgennorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('halfgennorm_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halfgennorm_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_halfgennorm_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('halfgennorm_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = halfgennorm_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_halfgennorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('halfgennorm_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = halfgennorm_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_halfgennorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('halfgennorm_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halfgennorm_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_halfgennorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('halfgennorm_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halfgennorm_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_halfgennorm_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('halfgennorm_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halfgennorm_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_halfgennorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('halfgennorm_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = halfgennorm_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_halfgennorm_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('halfgennorm_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = halfgennorm_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_halfgennorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('halfgennorm_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = halfgennorm_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_halfgennorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('halfgennorm_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = argus_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_argus_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('argus_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = argus_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_argus_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('argus_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = argus_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_argus_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('argus_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = argus_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_argus_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('argus_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = argus_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_argus_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('argus_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = argus_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_argus_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('argus_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = argus_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_argus_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('argus_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = argus_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_argus_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('argus_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = argus_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_argus_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('argus_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = argus_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_argus_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('argus_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = argus_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_argus_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('argus_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = argus_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_argus_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('argus_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = erlang_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_erlang_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('erlang_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = erlang_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_erlang_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('erlang_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = erlang_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_erlang_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('erlang_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = erlang_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_erlang_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('erlang_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = erlang_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_erlang_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('erlang_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = erlang_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_erlang_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('erlang_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = erlang_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_erlang_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('erlang_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = erlang_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_erlang_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('erlang_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = erlang_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_erlang_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('erlang_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = erlang_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_erlang_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('erlang_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = erlang_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_erlang_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('erlang_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = erlang_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_erlang_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('erlang_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = crystalball_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_crystalball_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('crystalball_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = crystalball_loglikelihood(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_crystalball_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('crystalball_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = crystalball_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_crystalball_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('crystalball_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = crystalball_loglikelihood(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_crystalball_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('crystalball_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = crystalball_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_crystalball_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('crystalball_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = crystalball_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_crystalball_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('crystalball_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = crystalball_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_crystalball_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('crystalball_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = crystalball_nnlf(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_crystalball_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('crystalball_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = crystalball_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_crystalball_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('crystalball_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = crystalball_nnlf(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_crystalball_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('crystalball_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = crystalball_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_crystalball_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('crystalball_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = crystalball_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_crystalball_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('crystalball_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = jf_skew_t_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_jf_skew_t_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('jf_skew_t_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = jf_skew_t_loglikelihood(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_jf_skew_t_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('jf_skew_t_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = jf_skew_t_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_jf_skew_t_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('jf_skew_t_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = jf_skew_t_loglikelihood(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_jf_skew_t_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('jf_skew_t_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = jf_skew_t_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_jf_skew_t_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('jf_skew_t_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = jf_skew_t_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_jf_skew_t_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('jf_skew_t_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = jf_skew_t_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_jf_skew_t_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('jf_skew_t_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = jf_skew_t_nnlf(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_jf_skew_t_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('jf_skew_t_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = jf_skew_t_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_jf_skew_t_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('jf_skew_t_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = jf_skew_t_nnlf(data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_jf_skew_t_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('jf_skew_t_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = jf_skew_t_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_jf_skew_t_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('jf_skew_t_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = jf_skew_t_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_jf_skew_t_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('jf_skew_t_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = pearson3_loglikelihood(data(:3), &
        0.3_dp,0.0_dp,1.0_dp)
    call scifort_pearson3_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('pearson3_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = pearson3_loglikelihood(data(:0), &
        0.3_dp,0.0_dp,1.0_dp)
    call scifort_pearson3_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('pearson3_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = pearson3_loglikelihood(data(:3), &
        0.3_dp,0.0_dp,0.0_dp)
    call scifort_pearson3_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.3_dp,0.0_dp,0.0_dp,value,status)
    call check_result('pearson3_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = pearson3_loglikelihood(data(:0), &
        0.3_dp,0.0_dp,0.0_dp)
    call scifort_pearson3_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.3_dp,0.0_dp,0.0_dp,value,status)
    call check_result('pearson3_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = pearson3_loglikelihood(data(:3), &
        0.3_dp,0.0_dp,1.0_dp)
    call scifort_pearson3_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('pearson3_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = pearson3_loglikelihood(data(:3), &
        0.3_dp,0.0_dp,1.0_dp)
    call scifort_pearson3_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('pearson3_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = pearson3_nnlf(data(:3), &
        0.3_dp,0.0_dp,1.0_dp)
    call scifort_pearson3_nnlf_f64( &
        3_c_int,data(:3), &
        0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('pearson3_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = pearson3_nnlf(data(:0), &
        0.3_dp,0.0_dp,1.0_dp)
    call scifort_pearson3_nnlf_f64( &
        0_c_int,data(:0), &
        0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('pearson3_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = pearson3_nnlf(data(:3), &
        0.3_dp,0.0_dp,0.0_dp)
    call scifort_pearson3_nnlf_f64( &
        3_c_int,data(:3), &
        0.3_dp,0.0_dp,0.0_dp,value,status)
    call check_result('pearson3_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = pearson3_nnlf(data(:0), &
        0.3_dp,0.0_dp,0.0_dp)
    call scifort_pearson3_nnlf_f64( &
        0_c_int,data(:0), &
        0.3_dp,0.0_dp,0.0_dp,value,status)
    call check_result('pearson3_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = pearson3_nnlf(data(:3), &
        0.3_dp,0.0_dp,1.0_dp)
    call scifort_pearson3_nnlf_f64( &
        3_c_int,data(:3), &
        0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('pearson3_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = pearson3_nnlf(data(:3), &
        0.3_dp,0.0_dp,1.0_dp)
    call scifort_pearson3_nnlf_f64( &
        3_c_int,data(:3), &
        0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('pearson3_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rel_breitwigner_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_rel_breitwigner_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('rel_breitwigner_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rel_breitwigner_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_rel_breitwigner_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('rel_breitwigner_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rel_breitwigner_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_rel_breitwigner_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('rel_breitwigner_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rel_breitwigner_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_rel_breitwigner_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('rel_breitwigner_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = rel_breitwigner_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_rel_breitwigner_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('rel_breitwigner_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = rel_breitwigner_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_rel_breitwigner_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('rel_breitwigner_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rel_breitwigner_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_rel_breitwigner_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('rel_breitwigner_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rel_breitwigner_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_rel_breitwigner_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('rel_breitwigner_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rel_breitwigner_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_rel_breitwigner_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('rel_breitwigner_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rel_breitwigner_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_rel_breitwigner_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('rel_breitwigner_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = rel_breitwigner_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_rel_breitwigner_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('rel_breitwigner_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = rel_breitwigner_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_rel_breitwigner_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('rel_breitwigner_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genexpon_loglikelihood(data(:3), &
        1.0_dp,2.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_genexpon_loglikelihood_f64( &
        3_c_int,data(:3), &
        1.0_dp,2.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genexpon_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genexpon_loglikelihood(data(:0), &
        1.0_dp,2.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_genexpon_loglikelihood_f64( &
        0_c_int,data(:0), &
        1.0_dp,2.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genexpon_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genexpon_loglikelihood(data(:3), &
        1.0_dp,2.0_dp,1.0_dp,0.0_dp,0.0_dp)
    call scifort_genexpon_loglikelihood_f64( &
        3_c_int,data(:3), &
        1.0_dp,2.0_dp,1.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('genexpon_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genexpon_loglikelihood(data(:0), &
        1.0_dp,2.0_dp,1.0_dp,0.0_dp,0.0_dp)
    call scifort_genexpon_loglikelihood_f64( &
        0_c_int,data(:0), &
        1.0_dp,2.0_dp,1.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('genexpon_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = genexpon_loglikelihood(data(:3), &
        1.0_dp,2.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_genexpon_loglikelihood_f64( &
        3_c_int,data(:3), &
        1.0_dp,2.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genexpon_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = genexpon_loglikelihood(data(:3), &
        1.0_dp,2.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_genexpon_loglikelihood_f64( &
        3_c_int,data(:3), &
        1.0_dp,2.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genexpon_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genexpon_nnlf(data(:3), &
        1.0_dp,2.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_genexpon_nnlf_f64( &
        3_c_int,data(:3), &
        1.0_dp,2.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genexpon_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genexpon_nnlf(data(:0), &
        1.0_dp,2.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_genexpon_nnlf_f64( &
        0_c_int,data(:0), &
        1.0_dp,2.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genexpon_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genexpon_nnlf(data(:3), &
        1.0_dp,2.0_dp,1.0_dp,0.0_dp,0.0_dp)
    call scifort_genexpon_nnlf_f64( &
        3_c_int,data(:3), &
        1.0_dp,2.0_dp,1.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('genexpon_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genexpon_nnlf(data(:0), &
        1.0_dp,2.0_dp,1.0_dp,0.0_dp,0.0_dp)
    call scifort_genexpon_nnlf_f64( &
        0_c_int,data(:0), &
        1.0_dp,2.0_dp,1.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('genexpon_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = genexpon_nnlf(data(:3), &
        1.0_dp,2.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_genexpon_nnlf_f64( &
        3_c_int,data(:3), &
        1.0_dp,2.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genexpon_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = genexpon_nnlf(data(:3), &
        1.0_dp,2.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_genexpon_nnlf_f64( &
        3_c_int,data(:3), &
        1.0_dp,2.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genexpon_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = skewnorm_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_skewnorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('skewnorm_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = skewnorm_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_skewnorm_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('skewnorm_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = skewnorm_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_skewnorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('skewnorm_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = skewnorm_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_skewnorm_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('skewnorm_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = skewnorm_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_skewnorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('skewnorm_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = skewnorm_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_skewnorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('skewnorm_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = skewnorm_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_skewnorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('skewnorm_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = skewnorm_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_skewnorm_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('skewnorm_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = skewnorm_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_skewnorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('skewnorm_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = skewnorm_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_skewnorm_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('skewnorm_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = skewnorm_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_skewnorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('skewnorm_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = skewnorm_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_skewnorm_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('skewnorm_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = tukeylambda_loglikelihood(data(:3), &
        0.2_dp,0.0_dp,1.0_dp)
    call scifort_tukeylambda_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.2_dp,0.0_dp,1.0_dp,value,status)
    call check_result('tukeylambda_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = tukeylambda_loglikelihood(data(:0), &
        0.2_dp,0.0_dp,1.0_dp)
    call scifort_tukeylambda_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.2_dp,0.0_dp,1.0_dp,value,status)
    call check_result('tukeylambda_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = tukeylambda_loglikelihood(data(:3), &
        0.2_dp,0.0_dp,0.0_dp)
    call scifort_tukeylambda_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.2_dp,0.0_dp,0.0_dp,value,status)
    call check_result('tukeylambda_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = tukeylambda_loglikelihood(data(:0), &
        0.2_dp,0.0_dp,0.0_dp)
    call scifort_tukeylambda_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.2_dp,0.0_dp,0.0_dp,value,status)
    call check_result('tukeylambda_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = tukeylambda_loglikelihood(data(:3), &
        0.2_dp,0.0_dp,1.0_dp)
    call scifort_tukeylambda_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.2_dp,0.0_dp,1.0_dp,value,status)
    call check_result('tukeylambda_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = tukeylambda_loglikelihood(data(:3), &
        0.2_dp,0.0_dp,1.0_dp)
    call scifort_tukeylambda_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.2_dp,0.0_dp,1.0_dp,value,status)
    call check_result('tukeylambda_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = tukeylambda_nnlf(data(:3), &
        0.2_dp,0.0_dp,1.0_dp)
    call scifort_tukeylambda_nnlf_f64( &
        3_c_int,data(:3), &
        0.2_dp,0.0_dp,1.0_dp,value,status)
    call check_result('tukeylambda_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = tukeylambda_nnlf(data(:0), &
        0.2_dp,0.0_dp,1.0_dp)
    call scifort_tukeylambda_nnlf_f64( &
        0_c_int,data(:0), &
        0.2_dp,0.0_dp,1.0_dp,value,status)
    call check_result('tukeylambda_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = tukeylambda_nnlf(data(:3), &
        0.2_dp,0.0_dp,0.0_dp)
    call scifort_tukeylambda_nnlf_f64( &
        3_c_int,data(:3), &
        0.2_dp,0.0_dp,0.0_dp,value,status)
    call check_result('tukeylambda_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = tukeylambda_nnlf(data(:0), &
        0.2_dp,0.0_dp,0.0_dp)
    call scifort_tukeylambda_nnlf_f64( &
        0_c_int,data(:0), &
        0.2_dp,0.0_dp,0.0_dp,value,status)
    call check_result('tukeylambda_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = tukeylambda_nnlf(data(:3), &
        0.2_dp,0.0_dp,1.0_dp)
    call scifort_tukeylambda_nnlf_f64( &
        3_c_int,data(:3), &
        0.2_dp,0.0_dp,1.0_dp,value,status)
    call check_result('tukeylambda_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = tukeylambda_nnlf(data(:3), &
        0.2_dp,0.0_dp,1.0_dp)
    call scifort_tukeylambda_nnlf_f64( &
        3_c_int,data(:3), &
        0.2_dp,0.0_dp,1.0_dp,value,status)
    call check_result('tukeylambda_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rice_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_rice_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('rice_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rice_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_rice_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('rice_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rice_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_rice_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('rice_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rice_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_rice_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('rice_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = rice_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_rice_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('rice_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = rice_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_rice_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('rice_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rice_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_rice_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('rice_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rice_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_rice_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('rice_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rice_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_rice_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('rice_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = rice_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_rice_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('rice_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = rice_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_rice_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('rice_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = rice_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_rice_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('rice_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = dpareto_lognorm_loglikelihood(data(:3), &
        0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_dpareto_lognorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('dpareto_lognorm_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = dpareto_lognorm_loglikelihood(data(:0), &
        0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_dpareto_lognorm_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('dpareto_lognorm_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = dpareto_lognorm_loglikelihood(data(:3), &
        0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_dpareto_lognorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('dpareto_lognorm_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = dpareto_lognorm_loglikelihood(data(:0), &
        0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_dpareto_lognorm_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('dpareto_lognorm_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = dpareto_lognorm_loglikelihood(data(:3), &
        0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_dpareto_lognorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('dpareto_lognorm_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = dpareto_lognorm_loglikelihood(data(:3), &
        0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_dpareto_lognorm_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('dpareto_lognorm_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = dpareto_lognorm_nnlf(data(:3), &
        0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_dpareto_lognorm_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('dpareto_lognorm_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = dpareto_lognorm_nnlf(data(:0), &
        0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_dpareto_lognorm_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('dpareto_lognorm_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = dpareto_lognorm_nnlf(data(:3), &
        0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_dpareto_lognorm_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('dpareto_lognorm_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = dpareto_lognorm_nnlf(data(:0), &
        0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,0.0_dp)
    call scifort_dpareto_lognorm_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('dpareto_lognorm_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = dpareto_lognorm_nnlf(data(:3), &
        0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_dpareto_lognorm_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('dpareto_lognorm_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = dpareto_lognorm_nnlf(data(:3), &
        0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_dpareto_lognorm_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('dpareto_lognorm_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = vonmises_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_vonmises_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('vonmises_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = vonmises_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_vonmises_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('vonmises_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = vonmises_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_vonmises_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('vonmises_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = vonmises_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_vonmises_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('vonmises_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = vonmises_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_vonmises_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('vonmises_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = vonmises_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_vonmises_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('vonmises_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = vonmises_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_vonmises_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('vonmises_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = vonmises_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_vonmises_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('vonmises_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = vonmises_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_vonmises_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('vonmises_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = vonmises_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_vonmises_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('vonmises_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = vonmises_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_vonmises_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('vonmises_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = vonmises_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_vonmises_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('vonmises_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = vonmises_line_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_vonmises_line_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('vonmises_line_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = vonmises_line_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_vonmises_line_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('vonmises_line_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = vonmises_line_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_vonmises_line_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('vonmises_line_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = vonmises_line_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_vonmises_line_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('vonmises_line_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = vonmises_line_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_vonmises_line_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('vonmises_line_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = vonmises_line_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_vonmises_line_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('vonmises_line_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = vonmises_line_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_vonmises_line_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('vonmises_line_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = vonmises_line_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_vonmises_line_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('vonmises_line_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = vonmises_line_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_vonmises_line_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('vonmises_line_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = vonmises_line_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_vonmises_line_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('vonmises_line_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = vonmises_line_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_vonmises_line_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('vonmises_line_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = vonmises_line_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_vonmises_line_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('vonmises_line_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kstwobign_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_kstwobign_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('kstwobign_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kstwobign_loglikelihood(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_kstwobign_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('kstwobign_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kstwobign_loglikelihood(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_kstwobign_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('kstwobign_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kstwobign_loglikelihood(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_kstwobign_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('kstwobign_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = kstwobign_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_kstwobign_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('kstwobign_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = kstwobign_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_kstwobign_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('kstwobign_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kstwobign_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_kstwobign_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('kstwobign_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kstwobign_nnlf(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_kstwobign_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('kstwobign_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kstwobign_nnlf(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_kstwobign_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('kstwobign_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kstwobign_nnlf(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_kstwobign_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('kstwobign_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = kstwobign_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_kstwobign_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('kstwobign_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = kstwobign_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_kstwobign_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('kstwobign_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = irwinhall_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_irwinhall_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('irwinhall_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = irwinhall_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_irwinhall_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('irwinhall_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = irwinhall_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_irwinhall_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('irwinhall_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = irwinhall_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_irwinhall_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('irwinhall_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = irwinhall_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_irwinhall_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('irwinhall_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = irwinhall_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_irwinhall_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('irwinhall_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = irwinhall_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_irwinhall_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('irwinhall_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = irwinhall_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_irwinhall_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('irwinhall_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = irwinhall_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_irwinhall_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('irwinhall_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = irwinhall_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_irwinhall_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('irwinhall_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = irwinhall_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_irwinhall_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('irwinhall_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = irwinhall_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_irwinhall_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('irwinhall_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = ksone_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_ksone_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('ksone_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = ksone_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_ksone_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('ksone_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = ksone_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_ksone_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('ksone_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = ksone_loglikelihood(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_ksone_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('ksone_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = ksone_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_ksone_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('ksone_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = ksone_loglikelihood(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_ksone_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('ksone_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = ksone_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_ksone_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('ksone_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = ksone_nnlf(data(:0), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_ksone_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('ksone_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = ksone_nnlf(data(:3), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_ksone_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('ksone_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = ksone_nnlf(data(:0), &
        2.0_dp,0.0_dp,0.0_dp)
    call scifort_ksone_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('ksone_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = ksone_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_ksone_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('ksone_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = ksone_nnlf(data(:3), &
        2.0_dp,0.0_dp,1.0_dp)
    call scifort_ksone_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('ksone_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kstwo_loglikelihood(data(:3), &
        2.0_dp,-0.5_dp,2.0_dp)
    call scifort_kstwo_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,-0.5_dp,2.0_dp,value,status)
    call check_result('kstwo_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kstwo_loglikelihood(data(:0), &
        2.0_dp,-0.5_dp,2.0_dp)
    call scifort_kstwo_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,-0.5_dp,2.0_dp,value,status)
    call check_result('kstwo_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kstwo_loglikelihood(data(:3), &
        2.0_dp,-0.5_dp,0.0_dp)
    call scifort_kstwo_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,-0.5_dp,0.0_dp,value,status)
    call check_result('kstwo_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kstwo_loglikelihood(data(:0), &
        2.0_dp,-0.5_dp,0.0_dp)
    call scifort_kstwo_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,-0.5_dp,0.0_dp,value,status)
    call check_result('kstwo_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = kstwo_loglikelihood(data(:3), &
        2.0_dp,-0.5_dp,2.0_dp)
    call scifort_kstwo_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,-0.5_dp,2.0_dp,value,status)
    call check_result('kstwo_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = kstwo_loglikelihood(data(:3), &
        2.0_dp,-0.5_dp,2.0_dp)
    call scifort_kstwo_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,-0.5_dp,2.0_dp,value,status)
    call check_result('kstwo_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kstwo_nnlf(data(:3), &
        2.0_dp,-0.5_dp,2.0_dp)
    call scifort_kstwo_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,-0.5_dp,2.0_dp,value,status)
    call check_result('kstwo_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kstwo_nnlf(data(:0), &
        2.0_dp,-0.5_dp,2.0_dp)
    call scifort_kstwo_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,-0.5_dp,2.0_dp,value,status)
    call check_result('kstwo_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kstwo_nnlf(data(:3), &
        2.0_dp,-0.5_dp,0.0_dp)
    call scifort_kstwo_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,-0.5_dp,0.0_dp,value,status)
    call check_result('kstwo_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = kstwo_nnlf(data(:0), &
        2.0_dp,-0.5_dp,0.0_dp)
    call scifort_kstwo_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,-0.5_dp,0.0_dp,value,status)
    call check_result('kstwo_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = kstwo_nnlf(data(:3), &
        2.0_dp,-0.5_dp,2.0_dp)
    call scifort_kstwo_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,-0.5_dp,2.0_dp,value,status)
    call check_result('kstwo_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = kstwo_nnlf(data(:3), &
        2.0_dp,-0.5_dp,2.0_dp)
    call scifort_kstwo_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,-0.5_dp,2.0_dp,value,status)
    call check_result('kstwo_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = levy_stable_loglikelihood(data(:3), &
        1.5_dp,0.3_dp,0.0_dp,1.0_dp)
    call scifort_levy_stable_loglikelihood_f64( &
        3_c_int,data(:3), &
        1.5_dp,0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('levy_stable_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = levy_stable_loglikelihood(data(:0), &
        1.5_dp,0.3_dp,0.0_dp,1.0_dp)
    call scifort_levy_stable_loglikelihood_f64( &
        0_c_int,data(:0), &
        1.5_dp,0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('levy_stable_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = levy_stable_loglikelihood(data(:3), &
        1.5_dp,0.3_dp,0.0_dp,0.0_dp)
    call scifort_levy_stable_loglikelihood_f64( &
        3_c_int,data(:3), &
        1.5_dp,0.3_dp,0.0_dp,0.0_dp,value,status)
    call check_result('levy_stable_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = levy_stable_loglikelihood(data(:0), &
        1.5_dp,0.3_dp,0.0_dp,0.0_dp)
    call scifort_levy_stable_loglikelihood_f64( &
        0_c_int,data(:0), &
        1.5_dp,0.3_dp,0.0_dp,0.0_dp,value,status)
    call check_result('levy_stable_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = levy_stable_loglikelihood(data(:3), &
        1.5_dp,0.3_dp,0.0_dp,1.0_dp)
    call scifort_levy_stable_loglikelihood_f64( &
        3_c_int,data(:3), &
        1.5_dp,0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('levy_stable_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = levy_stable_loglikelihood(data(:3), &
        1.5_dp,0.3_dp,0.0_dp,1.0_dp)
    call scifort_levy_stable_loglikelihood_f64( &
        3_c_int,data(:3), &
        1.5_dp,0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('levy_stable_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = levy_stable_nnlf(data(:3), &
        1.5_dp,0.3_dp,0.0_dp,1.0_dp)
    call scifort_levy_stable_nnlf_f64( &
        3_c_int,data(:3), &
        1.5_dp,0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('levy_stable_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = levy_stable_nnlf(data(:0), &
        1.5_dp,0.3_dp,0.0_dp,1.0_dp)
    call scifort_levy_stable_nnlf_f64( &
        0_c_int,data(:0), &
        1.5_dp,0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('levy_stable_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = levy_stable_nnlf(data(:3), &
        1.5_dp,0.3_dp,0.0_dp,0.0_dp)
    call scifort_levy_stable_nnlf_f64( &
        3_c_int,data(:3), &
        1.5_dp,0.3_dp,0.0_dp,0.0_dp,value,status)
    call check_result('levy_stable_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = levy_stable_nnlf(data(:0), &
        1.5_dp,0.3_dp,0.0_dp,0.0_dp)
    call scifort_levy_stable_nnlf_f64( &
        0_c_int,data(:0), &
        1.5_dp,0.3_dp,0.0_dp,0.0_dp,value,status)
    call check_result('levy_stable_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = levy_stable_nnlf(data(:3), &
        1.5_dp,0.3_dp,0.0_dp,1.0_dp)
    call scifort_levy_stable_nnlf_f64( &
        3_c_int,data(:3), &
        1.5_dp,0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('levy_stable_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = levy_stable_nnlf(data(:3), &
        1.5_dp,0.3_dp,0.0_dp,1.0_dp)
    call scifort_levy_stable_nnlf_f64( &
        3_c_int,data(:3), &
        1.5_dp,0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('levy_stable_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = studentized_range_loglikelihood(data(:3), &
        3.0_dp,10.0_dp,0.0_dp,1.0_dp)
    call scifort_studentized_range_loglikelihood_f64( &
        3_c_int,data(:3), &
        3.0_dp,10.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('studentized_range_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = studentized_range_loglikelihood(data(:0), &
        3.0_dp,10.0_dp,0.0_dp,1.0_dp)
    call scifort_studentized_range_loglikelihood_f64( &
        0_c_int,data(:0), &
        3.0_dp,10.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('studentized_range_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = studentized_range_loglikelihood(data(:3), &
        3.0_dp,10.0_dp,0.0_dp,0.0_dp)
    call scifort_studentized_range_loglikelihood_f64( &
        3_c_int,data(:3), &
        3.0_dp,10.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('studentized_range_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = studentized_range_loglikelihood(data(:0), &
        3.0_dp,10.0_dp,0.0_dp,0.0_dp)
    call scifort_studentized_range_loglikelihood_f64( &
        0_c_int,data(:0), &
        3.0_dp,10.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('studentized_range_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = studentized_range_loglikelihood(data(:3), &
        3.0_dp,10.0_dp,0.0_dp,1.0_dp)
    call scifort_studentized_range_loglikelihood_f64( &
        3_c_int,data(:3), &
        3.0_dp,10.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('studentized_range_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = studentized_range_loglikelihood(data(:3), &
        3.0_dp,10.0_dp,0.0_dp,1.0_dp)
    call scifort_studentized_range_loglikelihood_f64( &
        3_c_int,data(:3), &
        3.0_dp,10.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('studentized_range_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = studentized_range_nnlf(data(:3), &
        3.0_dp,10.0_dp,0.0_dp,1.0_dp)
    call scifort_studentized_range_nnlf_f64( &
        3_c_int,data(:3), &
        3.0_dp,10.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('studentized_range_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = studentized_range_nnlf(data(:0), &
        3.0_dp,10.0_dp,0.0_dp,1.0_dp)
    call scifort_studentized_range_nnlf_f64( &
        0_c_int,data(:0), &
        3.0_dp,10.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('studentized_range_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = studentized_range_nnlf(data(:3), &
        3.0_dp,10.0_dp,0.0_dp,0.0_dp)
    call scifort_studentized_range_nnlf_f64( &
        3_c_int,data(:3), &
        3.0_dp,10.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('studentized_range_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = studentized_range_nnlf(data(:0), &
        3.0_dp,10.0_dp,0.0_dp,0.0_dp)
    call scifort_studentized_range_nnlf_f64( &
        0_c_int,data(:0), &
        3.0_dp,10.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('studentized_range_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = studentized_range_nnlf(data(:3), &
        3.0_dp,10.0_dp,0.0_dp,1.0_dp)
    call scifort_studentized_range_nnlf_f64( &
        3_c_int,data(:3), &
        3.0_dp,10.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('studentized_range_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = studentized_range_nnlf(data(:3), &
        3.0_dp,10.0_dp,0.0_dp,1.0_dp)
    call scifort_studentized_range_nnlf_f64( &
        3_c_int,data(:3), &
        3.0_dp,10.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('studentized_range_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = ncx2_loglikelihood(data(:3), &
        3.0_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_ncx2_loglikelihood_f64( &
        3_c_int,data(:3), &
        3.0_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('ncx2_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = ncx2_loglikelihood(data(:0), &
        3.0_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_ncx2_loglikelihood_f64( &
        0_c_int,data(:0), &
        3.0_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('ncx2_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = ncx2_loglikelihood(data(:3), &
        3.0_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_ncx2_loglikelihood_f64( &
        3_c_int,data(:3), &
        3.0_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('ncx2_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = ncx2_loglikelihood(data(:0), &
        3.0_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_ncx2_loglikelihood_f64( &
        0_c_int,data(:0), &
        3.0_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('ncx2_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = ncx2_loglikelihood(data(:3), &
        3.0_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_ncx2_loglikelihood_f64( &
        3_c_int,data(:3), &
        3.0_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('ncx2_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = ncx2_loglikelihood(data(:3), &
        3.0_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_ncx2_loglikelihood_f64( &
        3_c_int,data(:3), &
        3.0_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('ncx2_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = ncx2_nnlf(data(:3), &
        3.0_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_ncx2_nnlf_f64( &
        3_c_int,data(:3), &
        3.0_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('ncx2_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = ncx2_nnlf(data(:0), &
        3.0_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_ncx2_nnlf_f64( &
        0_c_int,data(:0), &
        3.0_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('ncx2_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = ncx2_nnlf(data(:3), &
        3.0_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_ncx2_nnlf_f64( &
        3_c_int,data(:3), &
        3.0_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('ncx2_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = ncx2_nnlf(data(:0), &
        3.0_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_ncx2_nnlf_f64( &
        0_c_int,data(:0), &
        3.0_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('ncx2_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = ncx2_nnlf(data(:3), &
        3.0_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_ncx2_nnlf_f64( &
        3_c_int,data(:3), &
        3.0_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('ncx2_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = ncx2_nnlf(data(:3), &
        3.0_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_ncx2_nnlf_f64( &
        3_c_int,data(:3), &
        3.0_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('ncx2_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = ncf_loglikelihood(data(:3), &
        4.0_dp,5.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_ncf_loglikelihood_f64( &
        3_c_int,data(:3), &
        4.0_dp,5.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('ncf_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = ncf_loglikelihood(data(:0), &
        4.0_dp,5.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_ncf_loglikelihood_f64( &
        0_c_int,data(:0), &
        4.0_dp,5.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('ncf_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = ncf_loglikelihood(data(:3), &
        4.0_dp,5.0_dp,1.0_dp,0.0_dp,0.0_dp)
    call scifort_ncf_loglikelihood_f64( &
        3_c_int,data(:3), &
        4.0_dp,5.0_dp,1.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('ncf_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = ncf_loglikelihood(data(:0), &
        4.0_dp,5.0_dp,1.0_dp,0.0_dp,0.0_dp)
    call scifort_ncf_loglikelihood_f64( &
        0_c_int,data(:0), &
        4.0_dp,5.0_dp,1.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('ncf_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = ncf_loglikelihood(data(:3), &
        4.0_dp,5.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_ncf_loglikelihood_f64( &
        3_c_int,data(:3), &
        4.0_dp,5.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('ncf_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = ncf_loglikelihood(data(:3), &
        4.0_dp,5.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_ncf_loglikelihood_f64( &
        3_c_int,data(:3), &
        4.0_dp,5.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('ncf_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = ncf_nnlf(data(:3), &
        4.0_dp,5.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_ncf_nnlf_f64( &
        3_c_int,data(:3), &
        4.0_dp,5.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('ncf_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = ncf_nnlf(data(:0), &
        4.0_dp,5.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_ncf_nnlf_f64( &
        0_c_int,data(:0), &
        4.0_dp,5.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('ncf_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = ncf_nnlf(data(:3), &
        4.0_dp,5.0_dp,1.0_dp,0.0_dp,0.0_dp)
    call scifort_ncf_nnlf_f64( &
        3_c_int,data(:3), &
        4.0_dp,5.0_dp,1.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('ncf_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = ncf_nnlf(data(:0), &
        4.0_dp,5.0_dp,1.0_dp,0.0_dp,0.0_dp)
    call scifort_ncf_nnlf_f64( &
        0_c_int,data(:0), &
        4.0_dp,5.0_dp,1.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('ncf_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = ncf_nnlf(data(:3), &
        4.0_dp,5.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_ncf_nnlf_f64( &
        3_c_int,data(:3), &
        4.0_dp,5.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('ncf_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = ncf_nnlf(data(:3), &
        4.0_dp,5.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_ncf_nnlf_f64( &
        3_c_int,data(:3), &
        4.0_dp,5.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('ncf_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = geninvgauss_loglikelihood(data(:3), &
        0.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_geninvgauss_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('geninvgauss_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = geninvgauss_loglikelihood(data(:0), &
        0.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_geninvgauss_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('geninvgauss_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = geninvgauss_loglikelihood(data(:3), &
        0.5_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_geninvgauss_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.5_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('geninvgauss_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = geninvgauss_loglikelihood(data(:0), &
        0.5_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_geninvgauss_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.5_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('geninvgauss_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = geninvgauss_loglikelihood(data(:3), &
        0.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_geninvgauss_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('geninvgauss_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = geninvgauss_loglikelihood(data(:3), &
        0.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_geninvgauss_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('geninvgauss_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = geninvgauss_nnlf(data(:3), &
        0.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_geninvgauss_nnlf_f64( &
        3_c_int,data(:3), &
        0.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('geninvgauss_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = geninvgauss_nnlf(data(:0), &
        0.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_geninvgauss_nnlf_f64( &
        0_c_int,data(:0), &
        0.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('geninvgauss_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = geninvgauss_nnlf(data(:3), &
        0.5_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_geninvgauss_nnlf_f64( &
        3_c_int,data(:3), &
        0.5_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('geninvgauss_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = geninvgauss_nnlf(data(:0), &
        0.5_dp,2.0_dp,0.0_dp,0.0_dp)
    call scifort_geninvgauss_nnlf_f64( &
        0_c_int,data(:0), &
        0.5_dp,2.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('geninvgauss_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = geninvgauss_nnlf(data(:3), &
        0.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_geninvgauss_nnlf_f64( &
        3_c_int,data(:3), &
        0.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('geninvgauss_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = geninvgauss_nnlf(data(:3), &
        0.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_geninvgauss_nnlf_f64( &
        3_c_int,data(:3), &
        0.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('geninvgauss_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = norminvgauss_loglikelihood(data(:3), &
        2.0_dp,0.3_dp,0.0_dp,1.0_dp)
    call scifort_norminvgauss_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('norminvgauss_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = norminvgauss_loglikelihood(data(:0), &
        2.0_dp,0.3_dp,0.0_dp,1.0_dp)
    call scifort_norminvgauss_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('norminvgauss_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = norminvgauss_loglikelihood(data(:3), &
        2.0_dp,0.3_dp,0.0_dp,0.0_dp)
    call scifort_norminvgauss_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.3_dp,0.0_dp,0.0_dp,value,status)
    call check_result('norminvgauss_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = norminvgauss_loglikelihood(data(:0), &
        2.0_dp,0.3_dp,0.0_dp,0.0_dp)
    call scifort_norminvgauss_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.3_dp,0.0_dp,0.0_dp,value,status)
    call check_result('norminvgauss_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = norminvgauss_loglikelihood(data(:3), &
        2.0_dp,0.3_dp,0.0_dp,1.0_dp)
    call scifort_norminvgauss_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('norminvgauss_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = norminvgauss_loglikelihood(data(:3), &
        2.0_dp,0.3_dp,0.0_dp,1.0_dp)
    call scifort_norminvgauss_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('norminvgauss_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = norminvgauss_nnlf(data(:3), &
        2.0_dp,0.3_dp,0.0_dp,1.0_dp)
    call scifort_norminvgauss_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('norminvgauss_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = norminvgauss_nnlf(data(:0), &
        2.0_dp,0.3_dp,0.0_dp,1.0_dp)
    call scifort_norminvgauss_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('norminvgauss_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = norminvgauss_nnlf(data(:3), &
        2.0_dp,0.3_dp,0.0_dp,0.0_dp)
    call scifort_norminvgauss_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.3_dp,0.0_dp,0.0_dp,value,status)
    call check_result('norminvgauss_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = norminvgauss_nnlf(data(:0), &
        2.0_dp,0.3_dp,0.0_dp,0.0_dp)
    call scifort_norminvgauss_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.3_dp,0.0_dp,0.0_dp,value,status)
    call check_result('norminvgauss_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = norminvgauss_nnlf(data(:3), &
        2.0_dp,0.3_dp,0.0_dp,1.0_dp)
    call scifort_norminvgauss_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('norminvgauss_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = norminvgauss_nnlf(data(:3), &
        2.0_dp,0.3_dp,0.0_dp,1.0_dp)
    call scifort_norminvgauss_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('norminvgauss_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genhyperbolic_loglikelihood(data(:3), &
        0.5_dp,2.0_dp,0.3_dp,0.0_dp,1.0_dp)
    call scifort_genhyperbolic_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.5_dp,2.0_dp,0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genhyperbolic_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genhyperbolic_loglikelihood(data(:0), &
        0.5_dp,2.0_dp,0.3_dp,0.0_dp,1.0_dp)
    call scifort_genhyperbolic_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.5_dp,2.0_dp,0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genhyperbolic_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genhyperbolic_loglikelihood(data(:3), &
        0.5_dp,2.0_dp,0.3_dp,0.0_dp,0.0_dp)
    call scifort_genhyperbolic_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.5_dp,2.0_dp,0.3_dp,0.0_dp,0.0_dp,value,status)
    call check_result('genhyperbolic_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genhyperbolic_loglikelihood(data(:0), &
        0.5_dp,2.0_dp,0.3_dp,0.0_dp,0.0_dp)
    call scifort_genhyperbolic_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.5_dp,2.0_dp,0.3_dp,0.0_dp,0.0_dp,value,status)
    call check_result('genhyperbolic_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = genhyperbolic_loglikelihood(data(:3), &
        0.5_dp,2.0_dp,0.3_dp,0.0_dp,1.0_dp)
    call scifort_genhyperbolic_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.5_dp,2.0_dp,0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genhyperbolic_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = genhyperbolic_loglikelihood(data(:3), &
        0.5_dp,2.0_dp,0.3_dp,0.0_dp,1.0_dp)
    call scifort_genhyperbolic_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.5_dp,2.0_dp,0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genhyperbolic_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genhyperbolic_nnlf(data(:3), &
        0.5_dp,2.0_dp,0.3_dp,0.0_dp,1.0_dp)
    call scifort_genhyperbolic_nnlf_f64( &
        3_c_int,data(:3), &
        0.5_dp,2.0_dp,0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genhyperbolic_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genhyperbolic_nnlf(data(:0), &
        0.5_dp,2.0_dp,0.3_dp,0.0_dp,1.0_dp)
    call scifort_genhyperbolic_nnlf_f64( &
        0_c_int,data(:0), &
        0.5_dp,2.0_dp,0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genhyperbolic_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genhyperbolic_nnlf(data(:3), &
        0.5_dp,2.0_dp,0.3_dp,0.0_dp,0.0_dp)
    call scifort_genhyperbolic_nnlf_f64( &
        3_c_int,data(:3), &
        0.5_dp,2.0_dp,0.3_dp,0.0_dp,0.0_dp,value,status)
    call check_result('genhyperbolic_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = genhyperbolic_nnlf(data(:0), &
        0.5_dp,2.0_dp,0.3_dp,0.0_dp,0.0_dp)
    call scifort_genhyperbolic_nnlf_f64( &
        0_c_int,data(:0), &
        0.5_dp,2.0_dp,0.3_dp,0.0_dp,0.0_dp,value,status)
    call check_result('genhyperbolic_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = genhyperbolic_nnlf(data(:3), &
        0.5_dp,2.0_dp,0.3_dp,0.0_dp,1.0_dp)
    call scifort_genhyperbolic_nnlf_f64( &
        3_c_int,data(:3), &
        0.5_dp,2.0_dp,0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genhyperbolic_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = genhyperbolic_nnlf(data(:3), &
        0.5_dp,2.0_dp,0.3_dp,0.0_dp,1.0_dp)
    call scifort_genhyperbolic_nnlf_f64( &
        3_c_int,data(:3), &
        0.5_dp,2.0_dp,0.3_dp,0.0_dp,1.0_dp,value,status)
    call check_result('genhyperbolic_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = nct_loglikelihood(data(:3), &
        5.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_nct_loglikelihood_f64( &
        3_c_int,data(:3), &
        5.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('nct_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = nct_loglikelihood(data(:0), &
        5.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_nct_loglikelihood_f64( &
        0_c_int,data(:0), &
        5.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('nct_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = nct_loglikelihood(data(:3), &
        5.0_dp,1.0_dp,0.0_dp,0.0_dp)
    call scifort_nct_loglikelihood_f64( &
        3_c_int,data(:3), &
        5.0_dp,1.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('nct_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = nct_loglikelihood(data(:0), &
        5.0_dp,1.0_dp,0.0_dp,0.0_dp)
    call scifort_nct_loglikelihood_f64( &
        0_c_int,data(:0), &
        5.0_dp,1.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('nct_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = nct_loglikelihood(data(:3), &
        5.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_nct_loglikelihood_f64( &
        3_c_int,data(:3), &
        5.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('nct_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = nct_loglikelihood(data(:3), &
        5.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_nct_loglikelihood_f64( &
        3_c_int,data(:3), &
        5.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('nct_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = nct_nnlf(data(:3), &
        5.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_nct_nnlf_f64( &
        3_c_int,data(:3), &
        5.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('nct_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = nct_nnlf(data(:0), &
        5.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_nct_nnlf_f64( &
        0_c_int,data(:0), &
        5.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('nct_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = nct_nnlf(data(:3), &
        5.0_dp,1.0_dp,0.0_dp,0.0_dp)
    call scifort_nct_nnlf_f64( &
        3_c_int,data(:3), &
        5.0_dp,1.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('nct_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = nct_nnlf(data(:0), &
        5.0_dp,1.0_dp,0.0_dp,0.0_dp)
    call scifort_nct_nnlf_f64( &
        0_c_int,data(:0), &
        5.0_dp,1.0_dp,0.0_dp,0.0_dp,value,status)
    call check_result('nct_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = nct_nnlf(data(:3), &
        5.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_nct_nnlf_f64( &
        3_c_int,data(:3), &
        5.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('nct_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = nct_nnlf(data(:3), &
        5.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_nct_nnlf_f64( &
        3_c_int,data(:3), &
        5.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    call check_result('nct_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gausshyper_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,1.0_dp)
    call scifort_gausshyper_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gausshyper_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gausshyper_loglikelihood(data(:0), &
        2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,1.0_dp)
    call scifort_gausshyper_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gausshyper_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gausshyper_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,0.0_dp)
    call scifort_gausshyper_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,0.0_dp,value,status)
    call check_result('gausshyper_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gausshyper_loglikelihood(data(:0), &
        2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,0.0_dp)
    call scifort_gausshyper_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,0.0_dp,value,status)
    call check_result('gausshyper_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = gausshyper_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,1.0_dp)
    call scifort_gausshyper_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gausshyper_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = gausshyper_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,1.0_dp)
    call scifort_gausshyper_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gausshyper_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gausshyper_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,1.0_dp)
    call scifort_gausshyper_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gausshyper_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gausshyper_nnlf(data(:0), &
        2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,1.0_dp)
    call scifort_gausshyper_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gausshyper_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gausshyper_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,0.0_dp)
    call scifort_gausshyper_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,0.0_dp,value,status)
    call check_result('gausshyper_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = gausshyper_nnlf(data(:0), &
        2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,0.0_dp)
    call scifort_gausshyper_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,0.0_dp,value,status)
    call check_result('gausshyper_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = gausshyper_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,1.0_dp)
    call scifort_gausshyper_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gausshyper_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = gausshyper_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,1.0_dp)
    call scifort_gausshyper_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,1.0_dp,value,status)
    call check_result('gausshyper_nnlf:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = landau_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_landau_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('landau_loglikelihood:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = landau_loglikelihood(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_landau_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('landau_loglikelihood:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = landau_loglikelihood(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_landau_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('landau_loglikelihood:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = landau_loglikelihood(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_landau_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('landau_loglikelihood:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = landau_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_landau_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('landau_loglikelihood:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = landau_loglikelihood(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_landau_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('landau_loglikelihood:infinity')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = landau_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_landau_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('landau_nnlf:ordinary')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = landau_nnlf(data(:0), &
        0.0_dp,1.0_dp)
    call scifort_landau_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,1.0_dp,value,status)
    call check_result('landau_nnlf:empty')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = landau_nnlf(data(:3), &
        0.0_dp,0.0_dp)
    call scifort_landau_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,0.0_dp,value,status)
    call check_result('landau_nnlf:invalid_scale')
    data = [0.2_dp,0.4_dp,0.7_dp]
    expected = landau_nnlf(data(:0), &
        0.0_dp,0.0_dp)
    call scifort_landau_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,0.0_dp,value,status)
    call check_result('landau_nnlf:empty_invalid')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = landau_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_landau_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('landau_nnlf:nan')
    data = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = landau_nnlf(data(:3), &
        0.0_dp,1.0_dp)
    call scifort_landau_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,1.0_dp,value,status)
    call check_result('landau_nnlf:infinity')
contains
    subroutine check_result(label)
        character(len=*), intent(in) :: label !! family, method and scenario under test
        if (status /= 0) then
            print *, label,status
            error stop 'likelihood adapter status'
        end if
        if (ieee_is_nan(expected)) then
            if (.not. ieee_is_nan(value)) then
                print *, label,value,expected
                error stop 'likelihood NaN mismatch'
            end if
        else
            if (value /= expected) then
                print *, label,value,expected
                error stop 'likelihood native/C mismatch'
            end if
            if (value == 0.0_dp) then
                if (ieee_is_negative(value) .neqv. ieee_is_negative(expected)) &
                    error stop 'likelihood signed zero mismatch'
            end if
        end if
    end subroutine check_result
end program test_likelihood_continuous_c_api
