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
        burr12_fit
    use scifort_c_api_generated_fit
    implicit none
    real(c_double) :: exact(3),left(1),right(1),ilo(1),ihi(1),interval(1,2)
    real(c_double) :: lower(4),upper(4),guess(4),params(4),nllf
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
