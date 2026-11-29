! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
program test_fit_c_api
    use, intrinsic :: iso_c_binding, only : c_int, c_double
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_censored, only : censored_data, make_censored_data
    use scifort_fit, only : fit_result, &
        normal_fit, &
        exponential_fit, &
        logistic_fit, &
        laplace_fit, &
        cauchy_fit, &
        rayleigh_fit, &
        halfnorm_fit, &
        halfcauchy_fit, &
        halflogistic_fit, &
        gumbel_r_fit, &
        gumbel_l_fit, &
        uniform_fit, &
        weibull_fit, &
        lognormal_fit, &
        gamma_fit, &
        beta_fit, &
        invgamma_fit, &
        betaprime_fit, &
        burr_fit, &
        burr12_fit, &
        chi2_fit, &
        t_fit, &
        pareto_fit, &
        f_fit, &
        powerlaw_fit, &
        triang_fit, &
        genpareto_fit, &
        arcsine_fit, &
        lomax_fit, &
        chi_fit, &
        maxwell_fit, &
        cosine_fit, &
        semicircular_fit, &
        anglit_fit, &
        moyal_fit, &
        hypsecant_fit, &
        invgauss_fit, &
        levy_fit, &
        loglaplace_fit, &
        bradford_fit, &
        truncexpon_fit, &
        fisk_fit, &
        dweibull_fit, &
        alpha_fit, &
        fatiguelife_fit, &
        genlogistic_fit, &
        gennorm_fit, &
        nakagami_fit, &
        powernorm_fit, &
        loggamma_fit, &
        wald_fit, &
        gompertz_fit, &
        invweibull_fit, &
        genhalflogistic_fit, &
        exponpow_fit, &
        exponweib_fit, &
        powerlognorm_fit, &
        levy_l_fit, &
        weibull_max_fit, &
        rdist_fit, &
        skewcauchy_fit, &
        dgamma_fit, &
        laplace_asymmetric_fit, &
        truncnorm_fit, &
        loguniform_fit, &
        foldnorm_fit, &
        foldcauchy_fit, &
        recipinvgauss_fit, &
        truncpareto_fit, &
        exponnorm_fit, &
        johnsonsb_fit, &
        johnsonsu_fit, &
        trapezoid_fit, &
        mielke_fit, &
        gibrat_fit, &
        wrapcauchy_fit, &
        genextreme_fit, &
        kappa3_fit, &
        kappa4_fit, &
        truncweibull_min_fit, &
        gengamma_fit, &
        halfgennorm_fit, &
        argus_fit, &
        erlang_fit, &
        crystalball_fit, &
        jf_skew_t_fit, &
        pearson3_fit, &
        rel_breitwigner_fit, &
        genexpon_fit, &
        skewnorm_fit, &
        tukeylambda_fit, &
        rice_fit, &
        dpareto_lognorm_fit, &
        vonmises_fit, &
        vonmises_line_fit, &
        kstwobign_fit, &
        irwinhall_fit, &
        ksone_fit, &
        kstwo_fit, &
        levy_stable_fit, &
        studentized_range_fit, &
        ncx2_fit, &
        ncf_fit, &
        geninvgauss_fit, &
        norminvgauss_fit, &
        genhyperbolic_fit, &
        nct_fit, &
        gausshyper_fit, &
        landau_fit
    use scifort_c_api_generated_fit
    implicit none
    real(c_double) :: exact(3),left(1),right(1),ilo(1),ihi(1),interval(1,2)
    real(c_double) :: lower(6),upper(6),guess(6),params(6),nllf
    integer(c_int) :: iterations,evaluations,fit_status,success,status
    type(censored_data) :: sample
    type(fit_result) :: expected
    exact = [0.2_dp,0.4_dp,0.7_dp]
    left = [0.1_dp]
    right = [0.8_dp]
    ilo = [0.3_dp]
    ihi = [0.5_dp]
    interval(:,1) = ilo
    interval(:,2) = ihi
    sample = make_censored_data(exact,left,right,interval)
    lower(:2) = [-1.0_dp,0.05_dp]
    upper(:2) = [2.0_dp,2.0_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call normal_fit(exact,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_normal_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'normal')
    call normal_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_normal_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'normal')
    call normal_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_normal_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'normal')
    call normal_fit(sample,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_normal_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'normal_censored')
    call normal_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_normal_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'normal_censored')
    call normal_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_normal_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'normal_censored')
    lower(:2) = [0.0_dp,0.4_dp]
    upper(:2) = [0.0_dp,1.8_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call exponential_fit(exact,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_exponential_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'exponential')
    call exponential_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_exponential_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'exponential')
    call exponential_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_exponential_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'exponential')
    call exponential_fit(sample,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_exponential_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'exponential_censored')
    call exponential_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_exponential_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'exponential_censored')
    call exponential_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_exponential_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'exponential_censored')
    lower(:2) = [0.0_dp,0.4_dp]
    upper(:2) = [0.0_dp,1.8_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call logistic_fit(exact,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_logistic_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'logistic')
    call logistic_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_logistic_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'logistic')
    call logistic_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_logistic_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'logistic')
    call logistic_fit(sample,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_logistic_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'logistic_censored')
    call logistic_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_logistic_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'logistic_censored')
    call logistic_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_logistic_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'logistic_censored')
    lower(:2) = [0.0_dp,0.4_dp]
    upper(:2) = [0.0_dp,1.8_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call laplace_fit(exact,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_laplace_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'laplace')
    call laplace_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_laplace_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'laplace')
    call laplace_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_laplace_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'laplace')
    call laplace_fit(sample,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_laplace_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'laplace_censored')
    call laplace_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_laplace_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'laplace_censored')
    call laplace_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_laplace_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'laplace_censored')
    lower(:2) = [0.0_dp,0.4_dp]
    upper(:2) = [0.0_dp,1.8_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call cauchy_fit(exact,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_cauchy_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'cauchy')
    call cauchy_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_cauchy_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'cauchy')
    call cauchy_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_cauchy_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'cauchy')
    call cauchy_fit(sample,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_cauchy_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'cauchy_censored')
    call cauchy_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_cauchy_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'cauchy_censored')
    call cauchy_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_cauchy_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'cauchy_censored')
    lower(:2) = [0.0_dp,0.4_dp]
    upper(:2) = [0.0_dp,1.8_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call rayleigh_fit(exact,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_rayleigh_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'rayleigh')
    call rayleigh_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_rayleigh_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'rayleigh')
    call rayleigh_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_rayleigh_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'rayleigh')
    call rayleigh_fit(sample,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_rayleigh_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'rayleigh_censored')
    call rayleigh_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_rayleigh_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'rayleigh_censored')
    call rayleigh_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_rayleigh_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'rayleigh_censored')
    lower(:2) = [0.0_dp,0.4_dp]
    upper(:2) = [0.0_dp,1.8_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call halfnorm_fit(exact,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_halfnorm_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'halfnorm')
    call halfnorm_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_halfnorm_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'halfnorm')
    call halfnorm_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_halfnorm_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'halfnorm')
    call halfnorm_fit(sample,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_halfnorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'halfnorm_censored')
    call halfnorm_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_halfnorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'halfnorm_censored')
    call halfnorm_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_halfnorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'halfnorm_censored')
    lower(:2) = [0.0_dp,0.4_dp]
    upper(:2) = [0.0_dp,1.8_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call halfcauchy_fit(exact,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_halfcauchy_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'halfcauchy')
    call halfcauchy_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_halfcauchy_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'halfcauchy')
    call halfcauchy_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_halfcauchy_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'halfcauchy')
    call halfcauchy_fit(sample,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_halfcauchy_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'halfcauchy_censored')
    call halfcauchy_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_halfcauchy_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'halfcauchy_censored')
    call halfcauchy_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_halfcauchy_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'halfcauchy_censored')
    lower(:2) = [0.0_dp,0.4_dp]
    upper(:2) = [0.0_dp,1.8_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call halflogistic_fit(exact,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_halflogistic_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'halflogistic')
    call halflogistic_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_halflogistic_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'halflogistic')
    call halflogistic_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_halflogistic_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'halflogistic')
    call halflogistic_fit(sample,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_halflogistic_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'halflogistic_censored')
    call halflogistic_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_halflogistic_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'halflogistic_censored')
    call halflogistic_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_halflogistic_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'halflogistic_censored')
    lower(:2) = [0.0_dp,0.4_dp]
    upper(:2) = [0.0_dp,1.8_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call gumbel_r_fit(exact,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_gumbel_r_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'gumbel_r')
    call gumbel_r_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_gumbel_r_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'gumbel_r')
    call gumbel_r_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_gumbel_r_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'gumbel_r')
    call gumbel_r_fit(sample,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_gumbel_r_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'gumbel_r_censored')
    call gumbel_r_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_gumbel_r_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'gumbel_r_censored')
    call gumbel_r_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_gumbel_r_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'gumbel_r_censored')
    lower(:2) = [0.0_dp,0.4_dp]
    upper(:2) = [0.0_dp,1.8_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call gumbel_l_fit(exact,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_gumbel_l_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'gumbel_l')
    call gumbel_l_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_gumbel_l_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'gumbel_l')
    call gumbel_l_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_gumbel_l_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'gumbel_l')
    call gumbel_l_fit(sample,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_gumbel_l_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'gumbel_l_censored')
    call gumbel_l_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_gumbel_l_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'gumbel_l_censored')
    call gumbel_l_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_gumbel_l_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'gumbel_l_censored')
    lower(:2) = [0.0_dp,0.9_dp]
    upper(:2) = [0.0_dp,1.8_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call uniform_fit(exact,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_uniform_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'uniform')
    call uniform_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_uniform_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'uniform')
    call uniform_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_uniform_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'uniform')
    call uniform_fit(sample,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_uniform_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'uniform_censored')
    call uniform_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_uniform_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'uniform_censored')
    call uniform_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_uniform_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'uniform_censored')
    lower(:3) = [1.5_dp,0.0_dp,0.4_dp]
    upper(:3) = [1.5_dp,0.0_dp,1.8_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call weibull_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_weibull_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'weibull')
    call weibull_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_weibull_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'weibull')
    call weibull_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_weibull_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'weibull')
    call weibull_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_weibull_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'weibull_censored')
    call weibull_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_weibull_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'weibull_censored')
    call weibull_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_weibull_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'weibull_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.4_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.8_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call lognormal_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_lognormal_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'lognormal')
    call lognormal_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_lognormal_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'lognormal')
    call lognormal_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_lognormal_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'lognormal')
    call lognormal_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_lognormal_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'lognormal_censored')
    call lognormal_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_lognormal_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'lognormal_censored')
    call lognormal_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_lognormal_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'lognormal_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.4_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.8_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call gamma_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_gamma_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'gamma')
    call gamma_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_gamma_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'gamma')
    call gamma_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_gamma_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'gamma')
    call gamma_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_gamma_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'gamma_censored')
    call gamma_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_gamma_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'gamma_censored')
    call gamma_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_gamma_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'gamma_censored')
    lower(:4) = [1.2_dp,2.0_dp,0.0_dp,1.0_dp]
    upper(:4) = [3.0_dp,4.0_dp,0.0_dp,1.0_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call beta_fit(exact,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_beta_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'beta')
    call beta_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_beta_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'beta')
    call beta_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_beta_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'beta')
    call beta_fit(sample,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_beta_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'beta_censored')
    call beta_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_beta_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'beta_censored')
    call beta_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_beta_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'beta_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.4_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.8_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call invgamma_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_invgamma_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'invgamma')
    call invgamma_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_invgamma_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'invgamma')
    call invgamma_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_invgamma_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'invgamma')
    call invgamma_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_invgamma_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'invgamma_censored')
    call invgamma_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_invgamma_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'invgamma_censored')
    call invgamma_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_invgamma_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'invgamma_censored')
    lower(:4) = [2.0_dp,3.0_dp,0.0_dp,0.4_dp]
    upper(:4) = [2.0_dp,3.0_dp,0.0_dp,1.8_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call betaprime_fit(exact,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_betaprime_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'betaprime')
    call betaprime_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_betaprime_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'betaprime')
    call betaprime_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_betaprime_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'betaprime')
    call betaprime_fit(sample,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_betaprime_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'betaprime_censored')
    call betaprime_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_betaprime_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'betaprime_censored')
    call betaprime_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_betaprime_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'betaprime_censored')
    lower(:4) = [1.5_dp,2.0_dp,0.0_dp,0.4_dp]
    upper(:4) = [1.5_dp,2.0_dp,0.0_dp,1.8_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call burr_fit(exact,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_burr_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'burr')
    call burr_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_burr_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'burr')
    call burr_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_burr_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'burr')
    call burr_fit(sample,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_burr_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'burr_censored')
    call burr_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_burr_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'burr_censored')
    call burr_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_burr_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'burr_censored')
    lower(:4) = [1.5_dp,2.0_dp,0.0_dp,0.4_dp]
    upper(:4) = [1.5_dp,2.0_dp,0.0_dp,1.8_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call burr12_fit(exact,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_burr12_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'burr12')
    call burr12_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_burr12_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'burr12')
    call burr12_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_burr12_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'burr12')
    call burr12_fit(sample,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_burr12_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'burr12_censored')
    call burr12_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_burr12_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'burr12_censored')
    call burr12_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_burr12_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'burr12_censored')

    lower(:3) = [2.0_dp,0.0_dp,0.4_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.8_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call chi2_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_chi2_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'chi2')
    call chi2_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_chi2_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'chi2')
    call chi2_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_chi2_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'chi2')
    call chi2_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_chi2_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'chi2_censored')
    call chi2_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_chi2_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'chi2_censored')
    call chi2_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_chi2_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'chi2_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.4_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.8_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call t_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_t_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'t')
    call t_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_t_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'t')
    call t_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_t_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'t')
    call t_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_t_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'t_censored')
    call t_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_t_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'t_censored')
    call t_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_t_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'t_censored')
    lower(:3) = [2.0_dp,-1.0_dp,0.4_dp]
    upper(:3) = [2.0_dp,-1.0_dp,0.8_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call pareto_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_pareto_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'pareto')
    call pareto_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_pareto_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'pareto')
    call pareto_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_pareto_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'pareto')
    call pareto_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_pareto_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'pareto_censored')
    call pareto_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_pareto_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'pareto_censored')
    call pareto_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_pareto_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'pareto_censored')
    lower(:4) = [2.0_dp,3.0_dp,0.0_dp,0.4_dp]
    upper(:4) = [2.0_dp,3.0_dp,0.0_dp,1.8_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call f_fit(exact,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_f_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'f')
    call f_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_f_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'f')
    call f_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_f_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'f')
    call f_fit(sample,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_f_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'f_censored')
    call f_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_f_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'f_censored')
    call f_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_f_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'f_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.4_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.8_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call powerlaw_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_powerlaw_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'powerlaw')
    call powerlaw_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_powerlaw_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'powerlaw')
    call powerlaw_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_powerlaw_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'powerlaw')
    call powerlaw_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_powerlaw_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'powerlaw_censored')
    call powerlaw_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_powerlaw_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'powerlaw_censored')
    call powerlaw_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_powerlaw_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'powerlaw_censored')
    lower(:3) = [0.4_dp,0.0_dp,0.4_dp]
    upper(:3) = [0.4_dp,0.0_dp,1.8_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call triang_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_triang_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'triang')
    call triang_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_triang_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'triang')
    call triang_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_triang_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'triang')
    call triang_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_triang_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'triang_censored')
    call triang_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_triang_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'triang_censored')
    call triang_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_triang_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'triang_censored')
    lower(:3) = [0.3_dp,0.0_dp,0.4_dp]
    upper(:3) = [0.3_dp,0.0_dp,1.8_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call genpareto_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_genpareto_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'genpareto')
    call genpareto_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_genpareto_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'genpareto')
    call genpareto_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_genpareto_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'genpareto')
    call genpareto_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_genpareto_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'genpareto_censored')
    call genpareto_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_genpareto_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'genpareto_censored')
    call genpareto_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_genpareto_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'genpareto_censored')
    lower(:2) = [0.0_dp,0.4_dp]
    upper(:2) = [0.0_dp,1.8_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call arcsine_fit(exact,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_arcsine_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'arcsine')
    call arcsine_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_arcsine_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'arcsine')
    call arcsine_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_arcsine_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'arcsine')
    call arcsine_fit(sample,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_arcsine_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'arcsine_censored')
    call arcsine_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_arcsine_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'arcsine_censored')
    call arcsine_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_arcsine_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'arcsine_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.4_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.8_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call lomax_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_lomax_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'lomax')
    call lomax_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_lomax_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'lomax')
    call lomax_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_lomax_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'lomax')
    call lomax_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_lomax_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'lomax_censored')
    call lomax_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_lomax_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'lomax_censored')
    call lomax_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_lomax_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'lomax_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.4_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.8_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call chi_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_chi_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'chi')
    call chi_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_chi_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'chi')
    call chi_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_chi_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'chi')
    call chi_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_chi_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'chi_censored')
    call chi_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_chi_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'chi_censored')
    call chi_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_chi_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'chi_censored')
    lower(:2) = [0.0_dp,0.4_dp]
    upper(:2) = [0.0_dp,1.8_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call maxwell_fit(exact,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_maxwell_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'maxwell')
    call maxwell_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_maxwell_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'maxwell')
    call maxwell_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_maxwell_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'maxwell')
    call maxwell_fit(sample,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_maxwell_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'maxwell_censored')
    call maxwell_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_maxwell_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'maxwell_censored')
    call maxwell_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_maxwell_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'maxwell_censored')
    lower(:2) = [0.0_dp,0.4_dp]
    upper(:2) = [0.0_dp,1.8_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call cosine_fit(exact,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_cosine_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'cosine')
    call cosine_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_cosine_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'cosine')
    call cosine_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_cosine_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'cosine')
    call cosine_fit(sample,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_cosine_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'cosine_censored')
    call cosine_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_cosine_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'cosine_censored')
    call cosine_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_cosine_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'cosine_censored')
    lower(:2) = [0.0_dp,0.4_dp]
    upper(:2) = [0.0_dp,1.8_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call semicircular_fit(exact,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_semicircular_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'semicircular')
    call semicircular_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_semicircular_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'semicircular')
    call semicircular_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_semicircular_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'semicircular')
    call semicircular_fit(sample,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_semicircular_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'semicircular_censored')
    call semicircular_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_semicircular_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'semicircular_censored')
    call semicircular_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_semicircular_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'semicircular_censored')
    lower(:2) = [0.0_dp,0.4_dp]
    upper(:2) = [0.0_dp,1.8_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call anglit_fit(exact,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_anglit_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'anglit')
    call anglit_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_anglit_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'anglit')
    call anglit_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_anglit_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'anglit')
    call anglit_fit(sample,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_anglit_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'anglit_censored')
    call anglit_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_anglit_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'anglit_censored')
    call anglit_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_anglit_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'anglit_censored')
    lower(:2) = [0.0_dp,0.4_dp]
    upper(:2) = [0.0_dp,1.8_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call moyal_fit(exact,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_moyal_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'moyal')
    call moyal_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_moyal_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'moyal')
    call moyal_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_moyal_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'moyal')
    call moyal_fit(sample,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_moyal_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'moyal_censored')
    call moyal_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_moyal_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'moyal_censored')
    call moyal_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_moyal_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'moyal_censored')
    lower(:2) = [0.0_dp,0.4_dp]
    upper(:2) = [0.0_dp,1.8_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call hypsecant_fit(exact,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_hypsecant_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'hypsecant')
    call hypsecant_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_hypsecant_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'hypsecant')
    call hypsecant_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_hypsecant_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'hypsecant')
    call hypsecant_fit(sample,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_hypsecant_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'hypsecant_censored')
    call hypsecant_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_hypsecant_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'hypsecant_censored')
    call hypsecant_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_hypsecant_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'hypsecant_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.4_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.8_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call invgauss_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_invgauss_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'invgauss')
    call invgauss_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_invgauss_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'invgauss')
    call invgauss_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_invgauss_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'invgauss')
    call invgauss_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_invgauss_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'invgauss_censored')
    call invgauss_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_invgauss_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'invgauss_censored')
    call invgauss_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_invgauss_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'invgauss_censored')
    lower(:2) = [0.0_dp,0.4_dp]
    upper(:2) = [0.0_dp,1.8_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call levy_fit(exact,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_levy_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'levy')
    call levy_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_levy_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'levy')
    call levy_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_levy_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'levy')
    call levy_fit(sample,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_levy_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'levy_censored')
    call levy_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_levy_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'levy_censored')
    call levy_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_levy_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'levy_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.4_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.8_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call loglaplace_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_loglaplace_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'loglaplace')
    call loglaplace_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_loglaplace_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'loglaplace')
    call loglaplace_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_loglaplace_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'loglaplace')
    call loglaplace_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_loglaplace_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'loglaplace_censored')
    call loglaplace_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_loglaplace_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'loglaplace_censored')
    call loglaplace_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_loglaplace_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'loglaplace_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.4_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.8_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call bradford_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_bradford_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'bradford')
    call bradford_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_bradford_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'bradford')
    call bradford_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_bradford_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'bradford')
    call bradford_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_bradford_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'bradford_censored')
    call bradford_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_bradford_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'bradford_censored')
    call bradford_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_bradford_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'bradford_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.4_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.8_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call truncexpon_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_truncexpon_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'truncexpon')
    call truncexpon_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_truncexpon_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'truncexpon')
    call truncexpon_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_truncexpon_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'truncexpon')
    call truncexpon_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_truncexpon_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'truncexpon_censored')
    call truncexpon_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_truncexpon_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'truncexpon_censored')
    call truncexpon_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_truncexpon_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'truncexpon_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.4_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.8_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call fisk_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_fisk_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'fisk')
    call fisk_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_fisk_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'fisk')
    call fisk_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_fisk_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'fisk')
    call fisk_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_fisk_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'fisk_censored')
    call fisk_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_fisk_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'fisk_censored')
    call fisk_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_fisk_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'fisk_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.4_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.8_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call dweibull_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_dweibull_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'dweibull')
    call dweibull_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_dweibull_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'dweibull')
    call dweibull_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_dweibull_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'dweibull')
    call dweibull_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_dweibull_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'dweibull_censored')
    call dweibull_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_dweibull_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'dweibull_censored')
    call dweibull_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_dweibull_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'dweibull_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.4_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.8_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call alpha_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_alpha_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'alpha')
    call alpha_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_alpha_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'alpha')
    call alpha_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_alpha_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'alpha')
    call alpha_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_alpha_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'alpha_censored')
    call alpha_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_alpha_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'alpha_censored')
    call alpha_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_alpha_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'alpha_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.4_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.8_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call fatiguelife_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_fatiguelife_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'fatiguelife')
    call fatiguelife_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_fatiguelife_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'fatiguelife')
    call fatiguelife_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_fatiguelife_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'fatiguelife')
    call fatiguelife_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_fatiguelife_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'fatiguelife_censored')
    call fatiguelife_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_fatiguelife_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'fatiguelife_censored')
    call fatiguelife_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_fatiguelife_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'fatiguelife_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.4_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.8_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call genlogistic_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_genlogistic_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'genlogistic')
    call genlogistic_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_genlogistic_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'genlogistic')
    call genlogistic_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_genlogistic_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'genlogistic')
    call genlogistic_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_genlogistic_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'genlogistic_censored')
    call genlogistic_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_genlogistic_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'genlogistic_censored')
    call genlogistic_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_genlogistic_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'genlogistic_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.4_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.8_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call gennorm_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_gennorm_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'gennorm')
    call gennorm_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_gennorm_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'gennorm')
    call gennorm_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_gennorm_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'gennorm')
    call gennorm_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_gennorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'gennorm_censored')
    call gennorm_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_gennorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'gennorm_censored')
    call gennorm_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_gennorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'gennorm_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.4_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.8_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call nakagami_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_nakagami_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'nakagami')
    call nakagami_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_nakagami_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'nakagami')
    call nakagami_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_nakagami_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'nakagami')
    call nakagami_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_nakagami_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'nakagami_censored')
    call nakagami_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_nakagami_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'nakagami_censored')
    call nakagami_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_nakagami_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'nakagami_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.4_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.8_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call powernorm_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_powernorm_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'powernorm')
    call powernorm_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_powernorm_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'powernorm')
    call powernorm_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_powernorm_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'powernorm')
    call powernorm_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_powernorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'powernorm_censored')
    call powernorm_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_powernorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'powernorm_censored')
    call powernorm_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_powernorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'powernorm_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.4_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.8_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call loggamma_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_loggamma_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'loggamma')
    call loggamma_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_loggamma_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'loggamma')
    call loggamma_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_loggamma_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'loggamma')
    call loggamma_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_loggamma_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'loggamma_censored')
    call loggamma_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_loggamma_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'loggamma_censored')
    call loggamma_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_loggamma_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'loggamma_censored')

    lower(:2) = [0.0_dp,0.8_dp]
    upper(:2) = [0.0_dp,1.2_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call wald_fit(exact,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_wald_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'wald')
    call wald_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_wald_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'wald')
    call wald_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_wald_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'wald')
    call wald_fit(sample,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_wald_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'wald_censored')
    call wald_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_wald_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'wald_censored')
    call wald_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_wald_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'wald_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.8_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call gompertz_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_gompertz_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'gompertz')
    call gompertz_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_gompertz_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'gompertz')
    call gompertz_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_gompertz_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'gompertz')
    call gompertz_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_gompertz_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'gompertz_censored')
    call gompertz_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_gompertz_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'gompertz_censored')
    call gompertz_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_gompertz_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'gompertz_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.8_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call invweibull_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_invweibull_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'invweibull')
    call invweibull_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_invweibull_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'invweibull')
    call invweibull_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_invweibull_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'invweibull')
    call invweibull_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_invweibull_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'invweibull_censored')
    call invweibull_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_invweibull_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'invweibull_censored')
    call invweibull_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_invweibull_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'invweibull_censored')
    lower(:3) = [0.5_dp,0.0_dp,0.8_dp]
    upper(:3) = [0.5_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call genhalflogistic_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_genhalflogistic_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'genhalflogistic')
    call genhalflogistic_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_genhalflogistic_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'genhalflogistic')
    call genhalflogistic_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_genhalflogistic_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'genhalflogistic')
    call genhalflogistic_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_genhalflogistic_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'genhalflogistic_censored')
    call genhalflogistic_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_genhalflogistic_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'genhalflogistic_censored')
    call genhalflogistic_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_genhalflogistic_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'genhalflogistic_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.8_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call exponpow_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_exponpow_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'exponpow')
    call exponpow_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_exponpow_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'exponpow')
    call exponpow_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_exponpow_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'exponpow')
    call exponpow_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_exponpow_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'exponpow_censored')
    call exponpow_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_exponpow_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'exponpow_censored')
    call exponpow_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_exponpow_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'exponpow_censored')
    lower(:4) = [2.0_dp,3.0_dp,0.0_dp,0.8_dp]
    upper(:4) = [2.0_dp,3.0_dp,0.0_dp,1.2_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call exponweib_fit(exact,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_exponweib_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'exponweib')
    call exponweib_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_exponweib_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'exponweib')
    call exponweib_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_exponweib_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'exponweib')
    call exponweib_fit(sample,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_exponweib_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'exponweib_censored')
    call exponweib_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_exponweib_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'exponweib_censored')
    call exponweib_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_exponweib_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'exponweib_censored')
    lower(:4) = [2.0_dp,1.0_dp,0.0_dp,0.8_dp]
    upper(:4) = [2.0_dp,1.0_dp,0.0_dp,1.2_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call powerlognorm_fit(exact,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_powerlognorm_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'powerlognorm')
    call powerlognorm_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_powerlognorm_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'powerlognorm')
    call powerlognorm_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_powerlognorm_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'powerlognorm')
    call powerlognorm_fit(sample,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_powerlognorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'powerlognorm_censored')
    call powerlognorm_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_powerlognorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'powerlognorm_censored')
    call powerlognorm_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_powerlognorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'powerlognorm_censored')
    lower(:2) = [1.0_dp,0.8_dp]
    upper(:2) = [1.0_dp,1.2_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call levy_l_fit(exact,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_levy_l_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'levy_l')
    call levy_l_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_levy_l_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'levy_l')
    call levy_l_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_levy_l_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'levy_l')
    call levy_l_fit(sample,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_levy_l_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'levy_l_censored')
    call levy_l_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_levy_l_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'levy_l_censored')
    call levy_l_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_levy_l_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'levy_l_censored')
    lower(:3) = [2.0_dp,1.0_dp,0.8_dp]
    upper(:3) = [2.0_dp,1.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call weibull_max_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_weibull_max_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'weibull_max')
    call weibull_max_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_weibull_max_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'weibull_max')
    call weibull_max_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_weibull_max_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'weibull_max')
    call weibull_max_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_weibull_max_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'weibull_max_censored')
    call weibull_max_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_weibull_max_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'weibull_max_censored')
    call weibull_max_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_weibull_max_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'weibull_max_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.8_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call rdist_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_rdist_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'rdist')
    call rdist_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_rdist_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'rdist')
    call rdist_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_rdist_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'rdist')
    call rdist_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_rdist_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'rdist_censored')
    call rdist_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_rdist_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'rdist_censored')
    call rdist_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_rdist_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'rdist_censored')
    lower(:3) = [0.3_dp,0.0_dp,0.8_dp]
    upper(:3) = [0.3_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call skewcauchy_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_skewcauchy_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'skewcauchy')
    call skewcauchy_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_skewcauchy_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'skewcauchy')
    call skewcauchy_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_skewcauchy_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'skewcauchy')
    call skewcauchy_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_skewcauchy_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'skewcauchy_censored')
    call skewcauchy_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_skewcauchy_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'skewcauchy_censored')
    call skewcauchy_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_skewcauchy_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'skewcauchy_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.8_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call dgamma_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_dgamma_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'dgamma')
    call dgamma_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_dgamma_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'dgamma')
    call dgamma_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_dgamma_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'dgamma')
    call dgamma_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_dgamma_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'dgamma_censored')
    call dgamma_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_dgamma_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'dgamma_censored')
    call dgamma_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_dgamma_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'dgamma_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.8_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call laplace_asymmetric_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_laplace_asymmetric_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'laplace_asymmetric')
    call laplace_asymmetric_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_laplace_asymmetric_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'laplace_asymmetric')
    call laplace_asymmetric_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_laplace_asymmetric_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'laplace_asymmetric')
    call laplace_asymmetric_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_laplace_asymmetric_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'laplace_asymmetric_censored')
    call laplace_asymmetric_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_laplace_asymmetric_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'laplace_asymmetric_censored')
    call laplace_asymmetric_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_laplace_asymmetric_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'laplace_asymmetric_censored')
    lower(:4) = [-1.0_dp,2.0_dp,0.0_dp,0.8_dp]
    upper(:4) = [-1.0_dp,2.0_dp,0.0_dp,1.2_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call truncnorm_fit(exact,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_truncnorm_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'truncnorm')
    call truncnorm_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_truncnorm_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'truncnorm')
    call truncnorm_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_truncnorm_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'truncnorm')
    call truncnorm_fit(sample,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_truncnorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'truncnorm_censored')
    call truncnorm_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_truncnorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'truncnorm_censored')
    call truncnorm_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_truncnorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'truncnorm_censored')
    lower(:4) = [0.05_dp,2.0_dp,0.0_dp,0.8_dp]
    upper(:4) = [0.05_dp,2.0_dp,0.0_dp,1.2_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call loguniform_fit(exact,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_loguniform_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'loguniform')
    call loguniform_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_loguniform_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'loguniform')
    call loguniform_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_loguniform_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'loguniform')
    call loguniform_fit(sample,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_loguniform_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'loguniform_censored')
    call loguniform_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_loguniform_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'loguniform_censored')
    call loguniform_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_loguniform_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'loguniform_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.8_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call foldnorm_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_foldnorm_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'foldnorm')
    call foldnorm_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_foldnorm_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'foldnorm')
    call foldnorm_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_foldnorm_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'foldnorm')
    call foldnorm_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_foldnorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'foldnorm_censored')
    call foldnorm_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_foldnorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'foldnorm_censored')
    call foldnorm_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_foldnorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'foldnorm_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.8_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call foldcauchy_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_foldcauchy_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'foldcauchy')
    call foldcauchy_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_foldcauchy_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'foldcauchy')
    call foldcauchy_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_foldcauchy_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'foldcauchy')
    call foldcauchy_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_foldcauchy_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'foldcauchy_censored')
    call foldcauchy_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_foldcauchy_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'foldcauchy_censored')
    call foldcauchy_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_foldcauchy_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'foldcauchy_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.8_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call recipinvgauss_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_recipinvgauss_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'recipinvgauss')
    call recipinvgauss_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_recipinvgauss_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'recipinvgauss')
    call recipinvgauss_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_recipinvgauss_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'recipinvgauss')
    call recipinvgauss_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_recipinvgauss_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'recipinvgauss_censored')
    call recipinvgauss_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_recipinvgauss_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'recipinvgauss_censored')
    call recipinvgauss_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_recipinvgauss_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'recipinvgauss_censored')
    lower(:4) = [2.0_dp,4.0_dp,-1.0_dp,0.4_dp]
    upper(:4) = [2.0_dp,4.0_dp,-1.0_dp,0.6_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call truncpareto_fit(exact,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_truncpareto_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'truncpareto')
    call truncpareto_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_truncpareto_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'truncpareto')
    call truncpareto_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_truncpareto_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'truncpareto')
    call truncpareto_fit(sample,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_truncpareto_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'truncpareto_censored')
    call truncpareto_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_truncpareto_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'truncpareto_censored')
    call truncpareto_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_truncpareto_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'truncpareto_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.8_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call exponnorm_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_exponnorm_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'exponnorm')
    call exponnorm_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_exponnorm_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'exponnorm')
    call exponnorm_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_exponnorm_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'exponnorm')
    call exponnorm_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_exponnorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'exponnorm_censored')
    call exponnorm_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_exponnorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'exponnorm_censored')
    call exponnorm_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_exponnorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'exponnorm_censored')
    lower(:4) = [0.3_dp,1.0_dp,0.0_dp,0.8_dp]
    upper(:4) = [0.3_dp,1.0_dp,0.0_dp,1.2_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call johnsonsb_fit(exact,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_johnsonsb_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'johnsonsb')
    call johnsonsb_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_johnsonsb_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'johnsonsb')
    call johnsonsb_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_johnsonsb_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'johnsonsb')
    call johnsonsb_fit(sample,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_johnsonsb_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'johnsonsb_censored')
    call johnsonsb_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_johnsonsb_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'johnsonsb_censored')
    call johnsonsb_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_johnsonsb_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'johnsonsb_censored')
    lower(:4) = [0.3_dp,1.0_dp,0.0_dp,0.8_dp]
    upper(:4) = [0.3_dp,1.0_dp,0.0_dp,1.2_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call johnsonsu_fit(exact,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_johnsonsu_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'johnsonsu')
    call johnsonsu_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_johnsonsu_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'johnsonsu')
    call johnsonsu_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_johnsonsu_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'johnsonsu')
    call johnsonsu_fit(sample,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_johnsonsu_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'johnsonsu_censored')
    call johnsonsu_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_johnsonsu_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'johnsonsu_censored')
    call johnsonsu_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_johnsonsu_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'johnsonsu_censored')
    lower(:4) = [0.2_dp,0.7_dp,0.0_dp,0.8_dp]
    upper(:4) = [0.2_dp,0.7_dp,0.0_dp,1.2_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call trapezoid_fit(exact,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_trapezoid_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'trapezoid')
    call trapezoid_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_trapezoid_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'trapezoid')
    call trapezoid_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_trapezoid_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'trapezoid')
    call trapezoid_fit(sample,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_trapezoid_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'trapezoid_censored')
    call trapezoid_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_trapezoid_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'trapezoid_censored')
    call trapezoid_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_trapezoid_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'trapezoid_censored')
    lower(:4) = [2.0_dp,3.0_dp,0.0_dp,0.8_dp]
    upper(:4) = [2.0_dp,3.0_dp,0.0_dp,1.2_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call mielke_fit(exact,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_mielke_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'mielke')
    call mielke_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_mielke_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'mielke')
    call mielke_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_mielke_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'mielke')
    call mielke_fit(sample,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_mielke_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'mielke_censored')
    call mielke_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_mielke_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'mielke_censored')
    call mielke_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_mielke_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'mielke_censored')
    lower(:2) = [0.0_dp,0.8_dp]
    upper(:2) = [0.0_dp,1.2_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call gibrat_fit(exact,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_gibrat_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'gibrat')
    call gibrat_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_gibrat_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'gibrat')
    call gibrat_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_gibrat_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'gibrat')
    call gibrat_fit(sample,lower(:2),upper(:2),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_gibrat_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),0_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'gibrat_censored')
    call gibrat_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1000,tolerance=1e-7_dp)
    call scifort_gibrat_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1000_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'gibrat_censored')
    call gibrat_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_gibrat_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'gibrat_censored')
    lower(:3) = [0.4_dp,0.0_dp,0.8_dp]
    upper(:3) = [0.4_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call wrapcauchy_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_wrapcauchy_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'wrapcauchy')
    call wrapcauchy_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_wrapcauchy_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'wrapcauchy')
    call wrapcauchy_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_wrapcauchy_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'wrapcauchy')
    call wrapcauchy_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_wrapcauchy_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'wrapcauchy_censored')
    call wrapcauchy_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_wrapcauchy_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'wrapcauchy_censored')
    call wrapcauchy_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_wrapcauchy_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'wrapcauchy_censored')
    lower(:3) = [0.2_dp,0.0_dp,0.8_dp]
    upper(:3) = [0.2_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call genextreme_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_genextreme_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'genextreme')
    call genextreme_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_genextreme_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'genextreme')
    call genextreme_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_genextreme_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'genextreme')
    call genextreme_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_genextreme_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'genextreme_censored')
    call genextreme_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_genextreme_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'genextreme_censored')
    call genextreme_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_genextreme_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'genextreme_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.8_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call kappa3_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_kappa3_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'kappa3')
    call kappa3_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_kappa3_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'kappa3')
    call kappa3_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_kappa3_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'kappa3')
    call kappa3_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_kappa3_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'kappa3_censored')
    call kappa3_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_kappa3_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'kappa3_censored')
    call kappa3_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_kappa3_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'kappa3_censored')
    lower(:4) = [0.5_dp,0.2_dp,0.0_dp,0.8_dp]
    upper(:4) = [0.5_dp,0.2_dp,0.0_dp,1.2_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call kappa4_fit(exact,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_kappa4_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'kappa4')
    call kappa4_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_kappa4_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'kappa4')
    call kappa4_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_kappa4_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'kappa4')
    call kappa4_fit(sample,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_kappa4_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'kappa4_censored')
    call kappa4_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_kappa4_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'kappa4_censored')
    call kappa4_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_kappa4_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'kappa4_censored')
    lower(:5) = [2.0_dp,0.05_dp,2.0_dp,0.0_dp,0.8_dp]
    upper(:5) = [2.0_dp,0.05_dp,2.0_dp,0.0_dp,1.2_dp]
    guess(:5) = 0.5_dp*(lower(:5)+upper(:5))
    call truncweibull_min_fit(exact,lower(:5),upper(:5),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_truncweibull_min_fit_f64(3_c_int,5_c_int, &
        exact,lower(:5),upper(:5),guess(:5),0_c_int,1000_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'truncweibull_min')
    call truncweibull_min_fit(exact,lower(:5),upper(:5),expected, &
        guess=guess(:5),max_iter=1000,tolerance=1e-7_dp)
    call scifort_truncweibull_min_fit_f64(3_c_int,5_c_int, &
        exact,lower(:5),upper(:5),guess(:5),1_c_int,1000_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'truncweibull_min')
    call truncweibull_min_fit(exact,lower(:5),upper(:5),expected, &
        guess=guess(:5),max_iter=1,tolerance=1e-7_dp)
    call scifort_truncweibull_min_fit_f64(3_c_int,5_c_int, &
        exact,lower(:5),upper(:5),guess(:5),1_c_int,1_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'truncweibull_min')
    call truncweibull_min_fit(sample,lower(:5),upper(:5),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_truncweibull_min_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,5_c_int, &
        exact,left,right,ilo,ihi,lower(:5),upper(:5),guess(:5),0_c_int,1000_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'truncweibull_min_censored')
    call truncweibull_min_fit(sample,lower(:5),upper(:5),expected, &
        guess=guess(:5),max_iter=1000,tolerance=1e-7_dp)
    call scifort_truncweibull_min_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,5_c_int, &
        exact,left,right,ilo,ihi,lower(:5),upper(:5),guess(:5),1_c_int,1000_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'truncweibull_min_censored')
    call truncweibull_min_fit(sample,lower(:5),upper(:5),expected, &
        guess=guess(:5),max_iter=1,tolerance=1e-7_dp)
    call scifort_truncweibull_min_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,5_c_int, &
        exact,left,right,ilo,ihi,lower(:5),upper(:5),guess(:5),1_c_int,1_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'truncweibull_min_censored')
    lower(:4) = [2.0_dp,3.0_dp,0.0_dp,0.8_dp]
    upper(:4) = [2.0_dp,3.0_dp,0.0_dp,1.2_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call gengamma_fit(exact,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_gengamma_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'gengamma')
    call gengamma_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_gengamma_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'gengamma')
    call gengamma_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_gengamma_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'gengamma')
    call gengamma_fit(sample,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_gengamma_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'gengamma_censored')
    call gengamma_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_gengamma_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'gengamma_censored')
    call gengamma_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_gengamma_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'gengamma_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.8_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call halfgennorm_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_halfgennorm_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'halfgennorm')
    call halfgennorm_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_halfgennorm_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'halfgennorm')
    call halfgennorm_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_halfgennorm_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'halfgennorm')
    call halfgennorm_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_halfgennorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'halfgennorm_censored')
    call halfgennorm_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_halfgennorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'halfgennorm_censored')
    call halfgennorm_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_halfgennorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'halfgennorm_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.8_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call argus_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_argus_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'argus')
    call argus_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_argus_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'argus')
    call argus_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_argus_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'argus')
    call argus_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_argus_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'argus_censored')
    call argus_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_argus_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'argus_censored')
    call argus_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_argus_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'argus_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.8_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call erlang_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_erlang_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'erlang')
    call erlang_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_erlang_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'erlang')
    call erlang_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_erlang_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'erlang')
    call erlang_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_erlang_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'erlang_censored')
    call erlang_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_erlang_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'erlang_censored')
    call erlang_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_erlang_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'erlang_censored')
    lower(:4) = [2.0_dp,3.0_dp,0.0_dp,0.8_dp]
    upper(:4) = [2.0_dp,3.0_dp,0.0_dp,1.2_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call crystalball_fit(exact,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_crystalball_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'crystalball')
    call crystalball_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_crystalball_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'crystalball')
    call crystalball_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_crystalball_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'crystalball')
    call crystalball_fit(sample,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_crystalball_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'crystalball_censored')
    call crystalball_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_crystalball_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'crystalball_censored')
    call crystalball_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_crystalball_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'crystalball_censored')
    lower(:4) = [2.0_dp,3.0_dp,0.0_dp,0.8_dp]
    upper(:4) = [2.0_dp,3.0_dp,0.0_dp,1.2_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call jf_skew_t_fit(exact,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_jf_skew_t_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'jf_skew_t')
    call jf_skew_t_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_jf_skew_t_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'jf_skew_t')
    call jf_skew_t_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_jf_skew_t_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'jf_skew_t')
    call jf_skew_t_fit(sample,lower(:4),upper(:4),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_jf_skew_t_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),0_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'jf_skew_t_censored')
    call jf_skew_t_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1000,tolerance=1e-7_dp)
    call scifort_jf_skew_t_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1000_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'jf_skew_t_censored')
    call jf_skew_t_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_jf_skew_t_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'jf_skew_t_censored')
    lower(:3) = [0.3_dp,0.0_dp,0.8_dp]
    upper(:3) = [0.3_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call pearson3_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_pearson3_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'pearson3')
    call pearson3_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_pearson3_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'pearson3')
    call pearson3_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_pearson3_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'pearson3')
    call pearson3_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_pearson3_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'pearson3_censored')
    call pearson3_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_pearson3_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'pearson3_censored')
    call pearson3_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_pearson3_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'pearson3_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.8_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call rel_breitwigner_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_rel_breitwigner_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'rel_breitwigner')
    call rel_breitwigner_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_rel_breitwigner_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'rel_breitwigner')
    call rel_breitwigner_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_rel_breitwigner_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'rel_breitwigner')
    call rel_breitwigner_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_rel_breitwigner_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'rel_breitwigner_censored')
    call rel_breitwigner_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_rel_breitwigner_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'rel_breitwigner_censored')
    call rel_breitwigner_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_rel_breitwigner_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'rel_breitwigner_censored')
    lower(:5) = [1.0_dp,2.0_dp,1.0_dp,0.0_dp,0.8_dp]
    upper(:5) = [1.0_dp,2.0_dp,1.0_dp,0.0_dp,1.2_dp]
    guess(:5) = 0.5_dp*(lower(:5)+upper(:5))
    call genexpon_fit(exact,lower(:5),upper(:5),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_genexpon_fit_f64(3_c_int,5_c_int, &
        exact,lower(:5),upper(:5),guess(:5),0_c_int,1000_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'genexpon')
    call genexpon_fit(exact,lower(:5),upper(:5),expected, &
        guess=guess(:5),max_iter=1000,tolerance=1e-7_dp)
    call scifort_genexpon_fit_f64(3_c_int,5_c_int, &
        exact,lower(:5),upper(:5),guess(:5),1_c_int,1000_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'genexpon')
    call genexpon_fit(exact,lower(:5),upper(:5),expected, &
        guess=guess(:5),max_iter=1,tolerance=1e-7_dp)
    call scifort_genexpon_fit_f64(3_c_int,5_c_int, &
        exact,lower(:5),upper(:5),guess(:5),1_c_int,1_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'genexpon')
    call genexpon_fit(sample,lower(:5),upper(:5),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_genexpon_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,5_c_int, &
        exact,left,right,ilo,ihi,lower(:5),upper(:5),guess(:5),0_c_int,1000_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'genexpon_censored')
    call genexpon_fit(sample,lower(:5),upper(:5),expected, &
        guess=guess(:5),max_iter=1000,tolerance=1e-7_dp)
    call scifort_genexpon_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,5_c_int, &
        exact,left,right,ilo,ihi,lower(:5),upper(:5),guess(:5),1_c_int,1000_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'genexpon_censored')
    call genexpon_fit(sample,lower(:5),upper(:5),expected, &
        guess=guess(:5),max_iter=1,tolerance=1e-7_dp)
    call scifort_genexpon_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,5_c_int, &
        exact,left,right,ilo,ihi,lower(:5),upper(:5),guess(:5),1_c_int,1_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'genexpon_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.8_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call skewnorm_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_skewnorm_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'skewnorm')
    call skewnorm_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_skewnorm_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'skewnorm')
    call skewnorm_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_skewnorm_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'skewnorm')
    call skewnorm_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=1000,tolerance=1e-7_dp)
    call scifort_skewnorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'skewnorm_censored')
    call skewnorm_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1000,tolerance=1e-7_dp)
    call scifort_skewnorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1000_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'skewnorm_censored')
    call skewnorm_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_skewnorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'skewnorm_censored')

    ! Specialist comparisons use eight sweeps to bound quadrature-heavy test cost.
    ! Native/C agreement includes unsuccessful candidates and all diagnostics.
    lower(:3) = [0.2_dp,0.0_dp,0.8_dp]
    upper(:3) = [0.2_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call tukeylambda_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_tukeylambda_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'tukeylambda')
    call tukeylambda_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_tukeylambda_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'tukeylambda')
    call tukeylambda_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_tukeylambda_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'tukeylambda')
    call tukeylambda_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_tukeylambda_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'tukeylambda_censored')
    call tukeylambda_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_tukeylambda_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'tukeylambda_censored')
    call tukeylambda_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_tukeylambda_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'tukeylambda_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.8_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call rice_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_rice_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'rice')
    call rice_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_rice_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'rice')
    call rice_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_rice_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'rice')
    call rice_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_rice_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'rice_censored')
    call rice_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_rice_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'rice_censored')
    call rice_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_rice_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'rice_censored')
    lower(:6) = [0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,0.8_dp]
    upper(:6) = [0.0_dp,1.0_dp,2.0_dp,3.0_dp,0.0_dp,1.2_dp]
    guess(:6) = 0.5_dp*(lower(:6)+upper(:6))
    call dpareto_lognorm_fit(exact,lower(:6),upper(:6),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_dpareto_lognorm_fit_f64(3_c_int,6_c_int, &
        exact,lower(:6),upper(:6),guess(:6),0_c_int,8_c_int,1e-7_dp, &
        params(:6),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(6,'dpareto_lognorm')
    call dpareto_lognorm_fit(exact,lower(:6),upper(:6),expected, &
        guess=guess(:6),max_iter=8,tolerance=1e-7_dp)
    call scifort_dpareto_lognorm_fit_f64(3_c_int,6_c_int, &
        exact,lower(:6),upper(:6),guess(:6),1_c_int,8_c_int,1e-7_dp, &
        params(:6),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(6,'dpareto_lognorm')
    call dpareto_lognorm_fit(exact,lower(:6),upper(:6),expected, &
        guess=guess(:6),max_iter=1,tolerance=1e-7_dp)
    call scifort_dpareto_lognorm_fit_f64(3_c_int,6_c_int, &
        exact,lower(:6),upper(:6),guess(:6),1_c_int,1_c_int,1e-7_dp, &
        params(:6),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(6,'dpareto_lognorm')
    call dpareto_lognorm_fit(sample,lower(:6),upper(:6),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_dpareto_lognorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,6_c_int, &
        exact,left,right,ilo,ihi,lower(:6),upper(:6),guess(:6),0_c_int,8_c_int,1e-7_dp, &
        params(:6),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(6,'dpareto_lognorm_censored')
    call dpareto_lognorm_fit(sample,lower(:6),upper(:6),expected, &
        guess=guess(:6),max_iter=8,tolerance=1e-7_dp)
    call scifort_dpareto_lognorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,6_c_int, &
        exact,left,right,ilo,ihi,lower(:6),upper(:6),guess(:6),1_c_int,8_c_int,1e-7_dp, &
        params(:6),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(6,'dpareto_lognorm_censored')
    call dpareto_lognorm_fit(sample,lower(:6),upper(:6),expected, &
        guess=guess(:6),max_iter=1,tolerance=1e-7_dp)
    call scifort_dpareto_lognorm_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,6_c_int, &
        exact,left,right,ilo,ihi,lower(:6),upper(:6),guess(:6),1_c_int,1_c_int,1e-7_dp, &
        params(:6),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(6,'dpareto_lognorm_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.8_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call vonmises_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_vonmises_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'vonmises')
    call vonmises_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_vonmises_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'vonmises')
    call vonmises_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_vonmises_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'vonmises')
    call vonmises_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_vonmises_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'vonmises_censored')
    call vonmises_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_vonmises_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'vonmises_censored')
    call vonmises_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_vonmises_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'vonmises_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.8_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call vonmises_line_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_vonmises_line_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'vonmises_line')
    call vonmises_line_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_vonmises_line_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'vonmises_line')
    call vonmises_line_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_vonmises_line_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'vonmises_line')
    call vonmises_line_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_vonmises_line_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'vonmises_line_censored')
    call vonmises_line_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_vonmises_line_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'vonmises_line_censored')
    call vonmises_line_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_vonmises_line_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'vonmises_line_censored')
    lower(:2) = [0.0_dp,0.8_dp]
    upper(:2) = [0.0_dp,1.2_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call kstwobign_fit(exact,lower(:2),upper(:2),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_kstwobign_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),0_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'kstwobign')
    call kstwobign_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=8,tolerance=1e-7_dp)
    call scifort_kstwobign_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'kstwobign')
    call kstwobign_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_kstwobign_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'kstwobign')
    call kstwobign_fit(sample,lower(:2),upper(:2),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_kstwobign_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),0_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'kstwobign_censored')
    call kstwobign_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=8,tolerance=1e-7_dp)
    call scifort_kstwobign_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'kstwobign_censored')
    call kstwobign_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_kstwobign_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'kstwobign_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.8_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call irwinhall_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_irwinhall_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'irwinhall')
    call irwinhall_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_irwinhall_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'irwinhall')
    call irwinhall_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_irwinhall_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'irwinhall')
    call irwinhall_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_irwinhall_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'irwinhall_censored')
    call irwinhall_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_irwinhall_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'irwinhall_censored')
    call irwinhall_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_irwinhall_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'irwinhall_censored')
    lower(:3) = [2.0_dp,0.0_dp,0.8_dp]
    upper(:3) = [2.0_dp,0.0_dp,1.2_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call ksone_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_ksone_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'ksone')
    call ksone_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_ksone_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'ksone')
    call ksone_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_ksone_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'ksone')
    call ksone_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_ksone_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'ksone_censored')
    call ksone_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_ksone_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'ksone_censored')
    call ksone_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_ksone_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'ksone_censored')
    lower(:3) = [2.0_dp,-0.5_dp,1.6_dp]
    upper(:3) = [2.0_dp,-0.5_dp,2.4_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call kstwo_fit(exact,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_kstwo_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'kstwo')
    call kstwo_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_kstwo_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'kstwo')
    call kstwo_fit(exact,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_kstwo_fit_f64(3_c_int,3_c_int, &
        exact,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'kstwo')
    call kstwo_fit(sample,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_kstwo_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'kstwo_censored')
    call kstwo_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_kstwo_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'kstwo_censored')
    call kstwo_fit(sample,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_kstwo_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,3_c_int, &
        exact,left,right,ilo,ihi,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'kstwo_censored')
    lower(:4) = [1.5_dp,0.3_dp,0.0_dp,0.8_dp]
    upper(:4) = [1.5_dp,0.3_dp,0.0_dp,1.2_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call levy_stable_fit(exact,lower(:4),upper(:4),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_levy_stable_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),0_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'levy_stable')
    call levy_stable_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=8,tolerance=1e-7_dp)
    call scifort_levy_stable_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'levy_stable')
    call levy_stable_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_levy_stable_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'levy_stable')
    call levy_stable_fit(sample,lower(:4),upper(:4),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_levy_stable_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),0_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'levy_stable_censored')
    call levy_stable_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=8,tolerance=1e-7_dp)
    call scifort_levy_stable_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'levy_stable_censored')
    call levy_stable_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_levy_stable_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'levy_stable_censored')
    lower(:4) = [3.0_dp,10.0_dp,0.0_dp,0.8_dp]
    upper(:4) = [3.0_dp,10.0_dp,0.0_dp,1.2_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call studentized_range_fit(exact,lower(:4),upper(:4),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_studentized_range_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),0_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'studentized_range')
    call studentized_range_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=8,tolerance=1e-7_dp)
    call scifort_studentized_range_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'studentized_range')
    call studentized_range_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_studentized_range_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'studentized_range')
    call studentized_range_fit(sample,lower(:4),upper(:4),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_studentized_range_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),0_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'studentized_range_censored')
    call studentized_range_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=8,tolerance=1e-7_dp)
    call scifort_studentized_range_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'studentized_range_censored')
    call studentized_range_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_studentized_range_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'studentized_range_censored')
    lower(:4) = [3.0_dp,2.0_dp,0.0_dp,0.8_dp]
    upper(:4) = [3.0_dp,2.0_dp,0.0_dp,1.2_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call ncx2_fit(exact,lower(:4),upper(:4),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_ncx2_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),0_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'ncx2')
    call ncx2_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=8,tolerance=1e-7_dp)
    call scifort_ncx2_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'ncx2')
    call ncx2_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_ncx2_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'ncx2')
    call ncx2_fit(sample,lower(:4),upper(:4),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_ncx2_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),0_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'ncx2_censored')
    call ncx2_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=8,tolerance=1e-7_dp)
    call scifort_ncx2_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'ncx2_censored')
    call ncx2_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_ncx2_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'ncx2_censored')
    lower(:5) = [4.0_dp,5.0_dp,1.0_dp,0.0_dp,0.8_dp]
    upper(:5) = [4.0_dp,5.0_dp,1.0_dp,0.0_dp,1.2_dp]
    guess(:5) = 0.5_dp*(lower(:5)+upper(:5))
    call ncf_fit(exact,lower(:5),upper(:5),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_ncf_fit_f64(3_c_int,5_c_int, &
        exact,lower(:5),upper(:5),guess(:5),0_c_int,8_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'ncf')
    call ncf_fit(exact,lower(:5),upper(:5),expected, &
        guess=guess(:5),max_iter=8,tolerance=1e-7_dp)
    call scifort_ncf_fit_f64(3_c_int,5_c_int, &
        exact,lower(:5),upper(:5),guess(:5),1_c_int,8_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'ncf')
    call ncf_fit(exact,lower(:5),upper(:5),expected, &
        guess=guess(:5),max_iter=1,tolerance=1e-7_dp)
    call scifort_ncf_fit_f64(3_c_int,5_c_int, &
        exact,lower(:5),upper(:5),guess(:5),1_c_int,1_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'ncf')
    call ncf_fit(sample,lower(:5),upper(:5),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_ncf_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,5_c_int, &
        exact,left,right,ilo,ihi,lower(:5),upper(:5),guess(:5),0_c_int,8_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'ncf_censored')
    call ncf_fit(sample,lower(:5),upper(:5),expected, &
        guess=guess(:5),max_iter=8,tolerance=1e-7_dp)
    call scifort_ncf_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,5_c_int, &
        exact,left,right,ilo,ihi,lower(:5),upper(:5),guess(:5),1_c_int,8_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'ncf_censored')
    call ncf_fit(sample,lower(:5),upper(:5),expected, &
        guess=guess(:5),max_iter=1,tolerance=1e-7_dp)
    call scifort_ncf_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,5_c_int, &
        exact,left,right,ilo,ihi,lower(:5),upper(:5),guess(:5),1_c_int,1_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'ncf_censored')
    lower(:4) = [0.5_dp,2.0_dp,0.0_dp,0.8_dp]
    upper(:4) = [0.5_dp,2.0_dp,0.0_dp,1.2_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call geninvgauss_fit(exact,lower(:4),upper(:4),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_geninvgauss_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),0_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'geninvgauss')
    call geninvgauss_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=8,tolerance=1e-7_dp)
    call scifort_geninvgauss_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'geninvgauss')
    call geninvgauss_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_geninvgauss_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'geninvgauss')
    call geninvgauss_fit(sample,lower(:4),upper(:4),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_geninvgauss_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),0_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'geninvgauss_censored')
    call geninvgauss_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=8,tolerance=1e-7_dp)
    call scifort_geninvgauss_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'geninvgauss_censored')
    call geninvgauss_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_geninvgauss_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'geninvgauss_censored')
    lower(:4) = [2.0_dp,0.3_dp,0.0_dp,0.8_dp]
    upper(:4) = [2.0_dp,0.3_dp,0.0_dp,1.2_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call norminvgauss_fit(exact,lower(:4),upper(:4),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_norminvgauss_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),0_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'norminvgauss')
    call norminvgauss_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=8,tolerance=1e-7_dp)
    call scifort_norminvgauss_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'norminvgauss')
    call norminvgauss_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_norminvgauss_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'norminvgauss')
    call norminvgauss_fit(sample,lower(:4),upper(:4),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_norminvgauss_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),0_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'norminvgauss_censored')
    call norminvgauss_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=8,tolerance=1e-7_dp)
    call scifort_norminvgauss_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'norminvgauss_censored')
    call norminvgauss_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_norminvgauss_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'norminvgauss_censored')
    lower(:5) = [0.5_dp,2.0_dp,0.3_dp,0.0_dp,0.8_dp]
    upper(:5) = [0.5_dp,2.0_dp,0.3_dp,0.0_dp,1.2_dp]
    guess(:5) = 0.5_dp*(lower(:5)+upper(:5))
    call genhyperbolic_fit(exact,lower(:5),upper(:5),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_genhyperbolic_fit_f64(3_c_int,5_c_int, &
        exact,lower(:5),upper(:5),guess(:5),0_c_int,8_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'genhyperbolic')
    call genhyperbolic_fit(exact,lower(:5),upper(:5),expected, &
        guess=guess(:5),max_iter=8,tolerance=1e-7_dp)
    call scifort_genhyperbolic_fit_f64(3_c_int,5_c_int, &
        exact,lower(:5),upper(:5),guess(:5),1_c_int,8_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'genhyperbolic')
    call genhyperbolic_fit(exact,lower(:5),upper(:5),expected, &
        guess=guess(:5),max_iter=1,tolerance=1e-7_dp)
    call scifort_genhyperbolic_fit_f64(3_c_int,5_c_int, &
        exact,lower(:5),upper(:5),guess(:5),1_c_int,1_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'genhyperbolic')
    call genhyperbolic_fit(sample,lower(:5),upper(:5),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_genhyperbolic_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,5_c_int, &
        exact,left,right,ilo,ihi,lower(:5),upper(:5),guess(:5),0_c_int,8_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'genhyperbolic_censored')
    call genhyperbolic_fit(sample,lower(:5),upper(:5),expected, &
        guess=guess(:5),max_iter=8,tolerance=1e-7_dp)
    call scifort_genhyperbolic_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,5_c_int, &
        exact,left,right,ilo,ihi,lower(:5),upper(:5),guess(:5),1_c_int,8_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'genhyperbolic_censored')
    call genhyperbolic_fit(sample,lower(:5),upper(:5),expected, &
        guess=guess(:5),max_iter=1,tolerance=1e-7_dp)
    call scifort_genhyperbolic_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,5_c_int, &
        exact,left,right,ilo,ihi,lower(:5),upper(:5),guess(:5),1_c_int,1_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'genhyperbolic_censored')
    lower(:4) = [5.0_dp,1.0_dp,0.0_dp,0.8_dp]
    upper(:4) = [5.0_dp,1.0_dp,0.0_dp,1.2_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call nct_fit(exact,lower(:4),upper(:4),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_nct_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),0_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'nct')
    call nct_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=8,tolerance=1e-7_dp)
    call scifort_nct_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'nct')
    call nct_fit(exact,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_nct_fit_f64(3_c_int,4_c_int, &
        exact,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'nct')
    call nct_fit(sample,lower(:4),upper(:4),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_nct_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),0_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'nct_censored')
    call nct_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=8,tolerance=1e-7_dp)
    call scifort_nct_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'nct_censored')
    call nct_fit(sample,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_nct_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,4_c_int, &
        exact,left,right,ilo,ihi,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'nct_censored')
    lower(:6) = [2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,0.8_dp]
    upper(:6) = [2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,1.2_dp]
    guess(:6) = 0.5_dp*(lower(:6)+upper(:6))
    call gausshyper_fit(exact,lower(:6),upper(:6),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_gausshyper_fit_f64(3_c_int,6_c_int, &
        exact,lower(:6),upper(:6),guess(:6),0_c_int,8_c_int,1e-7_dp, &
        params(:6),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(6,'gausshyper')
    call gausshyper_fit(exact,lower(:6),upper(:6),expected, &
        guess=guess(:6),max_iter=8,tolerance=1e-7_dp)
    call scifort_gausshyper_fit_f64(3_c_int,6_c_int, &
        exact,lower(:6),upper(:6),guess(:6),1_c_int,8_c_int,1e-7_dp, &
        params(:6),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(6,'gausshyper')
    call gausshyper_fit(exact,lower(:6),upper(:6),expected, &
        guess=guess(:6),max_iter=1,tolerance=1e-7_dp)
    call scifort_gausshyper_fit_f64(3_c_int,6_c_int, &
        exact,lower(:6),upper(:6),guess(:6),1_c_int,1_c_int,1e-7_dp, &
        params(:6),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(6,'gausshyper')
    call gausshyper_fit(sample,lower(:6),upper(:6),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_gausshyper_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,6_c_int, &
        exact,left,right,ilo,ihi,lower(:6),upper(:6),guess(:6),0_c_int,8_c_int,1e-7_dp, &
        params(:6),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(6,'gausshyper_censored')
    call gausshyper_fit(sample,lower(:6),upper(:6),expected, &
        guess=guess(:6),max_iter=8,tolerance=1e-7_dp)
    call scifort_gausshyper_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,6_c_int, &
        exact,left,right,ilo,ihi,lower(:6),upper(:6),guess(:6),1_c_int,8_c_int,1e-7_dp, &
        params(:6),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(6,'gausshyper_censored')
    call gausshyper_fit(sample,lower(:6),upper(:6),expected, &
        guess=guess(:6),max_iter=1,tolerance=1e-7_dp)
    call scifort_gausshyper_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,6_c_int, &
        exact,left,right,ilo,ihi,lower(:6),upper(:6),guess(:6),1_c_int,1_c_int,1e-7_dp, &
        params(:6),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(6,'gausshyper_censored')
    lower(:2) = [0.0_dp,0.8_dp]
    upper(:2) = [0.0_dp,1.2_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call landau_fit(exact,lower(:2),upper(:2),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_landau_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),0_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'landau')
    call landau_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=8,tolerance=1e-7_dp)
    call scifort_landau_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'landau')
    call landau_fit(exact,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_landau_fit_f64(3_c_int,2_c_int, &
        exact,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'landau')
    call landau_fit(sample,lower(:2),upper(:2),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_landau_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),0_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'landau_censored')
    call landau_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=8,tolerance=1e-7_dp)
    call scifort_landau_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'landau_censored')
    call landau_fit(sample,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_landau_fit_censored_f64(3_c_int,1_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,ilo,ihi,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'landau_censored')

contains
    subroutine check_result(n,label)
        integer, intent(in) :: n !! parameter count under test
        character(len=*), intent(in) :: label !! diagnostic family and method
        if (status /= 0) then
            print *, label,status
            error stop 'fit adapter status'
        end if
        if (any(params(:n) /= expected%params)) error stop 'fit parameters native/C mismatch'
        if (.not. (ieee_is_nan(nllf) .and. ieee_is_nan(expected%nllf))) then
            if (nllf /= expected%nllf) error stop 'fit objective native/C mismatch'
        end if
        if (fit_status /= expected%status) error stop 'native fit status mismatch'
        if (success /= merge(1,0,expected%success)) error stop 'native success mismatch'
        if (iterations /= expected%iterations) error stop 'native iterations mismatch'
        if (evaluations /= expected%evaluations) error stop 'native evaluations mismatch'
    end subroutine check_result
end program test_fit_c_api
