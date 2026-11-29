! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
program test_fit_discrete_c_api
    use, intrinsic :: iso_c_binding, only : c_int
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_fit, only : fit_result, &
        bernoulli_fit, &
        poisson_fit, &
        geometric_fit, &
        binomial_fit, &
        negative_binomial_fit, &
        randint_fit, &
        planck_fit, &
        dlaplace_fit, &
        logser_fit, &
        betabinom_fit, &
        hypergeom_fit, &
        nhypergeom_fit, &
        boltzmann_fit, &
        betanbinom_fit, &
        yulesimon_fit, &
        zipf_fit, &
        zipfian_fit, &
        skellam_fit, &
        nchypergeom_fisher_fit, &
        nchypergeom_wallenius_fit, &
        poisson_binom_fit
    use scifort_c_api_generated_fit
    implicit none
    real(dp) :: data(3),lower(5),upper(5),guess(5),params(5),nllf
    integer(c_int) :: idata(3),iterations,evaluations,fit_status,success,status
    type(fit_result) :: expected

    data = [0.0_dp,1.0_dp,1.0_dp]
    idata = int(data,c_int)
    lower(:2) = [0.30000000000000004_dp,0.0_dp]
    upper(:2) = [0.5_dp,0.0_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call bernoulli_fit(data,lower(:2),upper(:2),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_bernoulli_fit_f64(3_c_int,2_c_int, &
        data,lower(:2),upper(:2),guess(:2),0_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'bernoulli')
    call bernoulli_fit(data,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=8,tolerance=1e-7_dp)
    call scifort_bernoulli_fit_f64(3_c_int,2_c_int, &
        data,lower(:2),upper(:2),guess(:2),1_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'bernoulli')
    call bernoulli_fit(data,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_bernoulli_fit_f64(3_c_int,2_c_int, &
        data,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'bernoulli')
    call bernoulli_fit(idata,lower(:2),upper(:2),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_bernoulli_fit_int_f64(3_c_int,2_c_int, &
        idata,lower(:2),upper(:2),guess(:2),0_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'bernoulli_int')
    call bernoulli_fit(idata,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=8,tolerance=1e-7_dp)
    call scifort_bernoulli_fit_int_f64(3_c_int,2_c_int, &
        idata,lower(:2),upper(:2),guess(:2),1_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'bernoulli_int')
    call bernoulli_fit(idata,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_bernoulli_fit_int_f64(3_c_int,2_c_int, &
        idata,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'bernoulli_int')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    lower(:2) = [1.9_dp,0.0_dp]
    upper(:2) = [2.1_dp,0.0_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call poisson_fit(data,lower(:2),upper(:2),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_poisson_fit_f64(3_c_int,2_c_int, &
        data,lower(:2),upper(:2),guess(:2),0_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'poisson')
    call poisson_fit(data,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=8,tolerance=1e-7_dp)
    call scifort_poisson_fit_f64(3_c_int,2_c_int, &
        data,lower(:2),upper(:2),guess(:2),1_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'poisson')
    call poisson_fit(data,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_poisson_fit_f64(3_c_int,2_c_int, &
        data,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'poisson')
    call poisson_fit(idata,lower(:2),upper(:2),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_poisson_fit_int_f64(3_c_int,2_c_int, &
        idata,lower(:2),upper(:2),guess(:2),0_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'poisson_int')
    call poisson_fit(idata,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=8,tolerance=1e-7_dp)
    call scifort_poisson_fit_int_f64(3_c_int,2_c_int, &
        idata,lower(:2),upper(:2),guess(:2),1_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'poisson_int')
    call poisson_fit(idata,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_poisson_fit_int_f64(3_c_int,2_c_int, &
        idata,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'poisson_int')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    lower(:2) = [0.30000000000000004_dp,0.0_dp]
    upper(:2) = [0.5_dp,0.0_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call geometric_fit(data,lower(:2),upper(:2),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_geometric_fit_f64(3_c_int,2_c_int, &
        data,lower(:2),upper(:2),guess(:2),0_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'geometric')
    call geometric_fit(data,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=8,tolerance=1e-7_dp)
    call scifort_geometric_fit_f64(3_c_int,2_c_int, &
        data,lower(:2),upper(:2),guess(:2),1_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'geometric')
    call geometric_fit(data,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_geometric_fit_f64(3_c_int,2_c_int, &
        data,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'geometric')
    call geometric_fit(idata,lower(:2),upper(:2),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_geometric_fit_int_f64(3_c_int,2_c_int, &
        idata,lower(:2),upper(:2),guess(:2),0_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'geometric_int')
    call geometric_fit(idata,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=8,tolerance=1e-7_dp)
    call scifort_geometric_fit_int_f64(3_c_int,2_c_int, &
        idata,lower(:2),upper(:2),guess(:2),1_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'geometric_int')
    call geometric_fit(idata,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_geometric_fit_int_f64(3_c_int,2_c_int, &
        idata,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'geometric_int')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    lower(:3) = [5.0_dp,0.30000000000000004_dp,0.0_dp]
    upper(:3) = [5.0_dp,0.5_dp,0.0_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call binomial_fit(data,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_binomial_fit_f64(3_c_int,3_c_int, &
        data,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'binomial')
    call binomial_fit(data,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_binomial_fit_f64(3_c_int,3_c_int, &
        data,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'binomial')
    call binomial_fit(data,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_binomial_fit_f64(3_c_int,3_c_int, &
        data,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'binomial')
    call binomial_fit(idata,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_binomial_fit_int_f64(3_c_int,3_c_int, &
        idata,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'binomial_int')
    call binomial_fit(idata,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_binomial_fit_int_f64(3_c_int,3_c_int, &
        idata,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'binomial_int')
    call binomial_fit(idata,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_binomial_fit_int_f64(3_c_int,3_c_int, &
        idata,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'binomial_int')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    lower(:3) = [3.0_dp,0.30000000000000004_dp,0.0_dp]
    upper(:3) = [3.0_dp,0.5_dp,0.0_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call negative_binomial_fit(data,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_negative_binomial_fit_f64(3_c_int,3_c_int, &
        data,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'negative_binomial')
    call negative_binomial_fit(data,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_negative_binomial_fit_f64(3_c_int,3_c_int, &
        data,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'negative_binomial')
    call negative_binomial_fit(data,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_negative_binomial_fit_f64(3_c_int,3_c_int, &
        data,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'negative_binomial')
    call negative_binomial_fit(idata,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_negative_binomial_fit_int_f64(3_c_int,3_c_int, &
        idata,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'negative_binomial_int')
    call negative_binomial_fit(idata,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_negative_binomial_fit_int_f64(3_c_int,3_c_int, &
        idata,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'negative_binomial_int')
    call negative_binomial_fit(idata,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_negative_binomial_fit_int_f64(3_c_int,3_c_int, &
        idata,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'negative_binomial_int')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    lower(:3) = [0.0_dp,5.0_dp,-1.0_dp]
    upper(:3) = [0.0_dp,5.0_dp,1.0_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call randint_fit(data,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_randint_fit_f64(3_c_int,3_c_int, &
        data,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'randint')
    call randint_fit(data,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_randint_fit_f64(3_c_int,3_c_int, &
        data,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'randint')
    call randint_fit(data,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_randint_fit_f64(3_c_int,3_c_int, &
        data,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'randint')
    call randint_fit(idata,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_randint_fit_int_f64(3_c_int,3_c_int, &
        idata,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'randint_int')
    call randint_fit(idata,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_randint_fit_int_f64(3_c_int,3_c_int, &
        idata,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'randint_int')
    call randint_fit(idata,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_randint_fit_int_f64(3_c_int,3_c_int, &
        idata,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'randint_int')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    lower(:2) = [0.6_dp,0.0_dp]
    upper(:2) = [0.7999999999999999_dp,0.0_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call planck_fit(data,lower(:2),upper(:2),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_planck_fit_f64(3_c_int,2_c_int, &
        data,lower(:2),upper(:2),guess(:2),0_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'planck')
    call planck_fit(data,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=8,tolerance=1e-7_dp)
    call scifort_planck_fit_f64(3_c_int,2_c_int, &
        data,lower(:2),upper(:2),guess(:2),1_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'planck')
    call planck_fit(data,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_planck_fit_f64(3_c_int,2_c_int, &
        data,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'planck')
    call planck_fit(idata,lower(:2),upper(:2),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_planck_fit_int_f64(3_c_int,2_c_int, &
        idata,lower(:2),upper(:2),guess(:2),0_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'planck_int')
    call planck_fit(idata,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=8,tolerance=1e-7_dp)
    call scifort_planck_fit_int_f64(3_c_int,2_c_int, &
        idata,lower(:2),upper(:2),guess(:2),1_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'planck_int')
    call planck_fit(idata,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_planck_fit_int_f64(3_c_int,2_c_int, &
        idata,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'planck_int')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    lower(:2) = [0.6_dp,0.0_dp]
    upper(:2) = [0.7999999999999999_dp,0.0_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call dlaplace_fit(data,lower(:2),upper(:2),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_dlaplace_fit_f64(3_c_int,2_c_int, &
        data,lower(:2),upper(:2),guess(:2),0_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'dlaplace')
    call dlaplace_fit(data,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=8,tolerance=1e-7_dp)
    call scifort_dlaplace_fit_f64(3_c_int,2_c_int, &
        data,lower(:2),upper(:2),guess(:2),1_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'dlaplace')
    call dlaplace_fit(data,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_dlaplace_fit_f64(3_c_int,2_c_int, &
        data,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'dlaplace')
    call dlaplace_fit(idata,lower(:2),upper(:2),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_dlaplace_fit_int_f64(3_c_int,2_c_int, &
        idata,lower(:2),upper(:2),guess(:2),0_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'dlaplace_int')
    call dlaplace_fit(idata,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=8,tolerance=1e-7_dp)
    call scifort_dlaplace_fit_int_f64(3_c_int,2_c_int, &
        idata,lower(:2),upper(:2),guess(:2),1_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'dlaplace_int')
    call dlaplace_fit(idata,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_dlaplace_fit_int_f64(3_c_int,2_c_int, &
        idata,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'dlaplace_int')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    lower(:2) = [0.30000000000000004_dp,0.0_dp]
    upper(:2) = [0.5_dp,0.0_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call logser_fit(data,lower(:2),upper(:2),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_logser_fit_f64(3_c_int,2_c_int, &
        data,lower(:2),upper(:2),guess(:2),0_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'logser')
    call logser_fit(data,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=8,tolerance=1e-7_dp)
    call scifort_logser_fit_f64(3_c_int,2_c_int, &
        data,lower(:2),upper(:2),guess(:2),1_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'logser')
    call logser_fit(data,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_logser_fit_f64(3_c_int,2_c_int, &
        data,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'logser')
    call logser_fit(idata,lower(:2),upper(:2),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_logser_fit_int_f64(3_c_int,2_c_int, &
        idata,lower(:2),upper(:2),guess(:2),0_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'logser_int')
    call logser_fit(idata,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=8,tolerance=1e-7_dp)
    call scifort_logser_fit_int_f64(3_c_int,2_c_int, &
        idata,lower(:2),upper(:2),guess(:2),1_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'logser_int')
    call logser_fit(idata,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_logser_fit_int_f64(3_c_int,2_c_int, &
        idata,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'logser_int')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    lower(:4) = [5.0_dp,1.9_dp,3.0_dp,0.0_dp]
    upper(:4) = [5.0_dp,2.1_dp,3.0_dp,0.0_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call betabinom_fit(data,lower(:4),upper(:4),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_betabinom_fit_f64(3_c_int,4_c_int, &
        data,lower(:4),upper(:4),guess(:4),0_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'betabinom')
    call betabinom_fit(data,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=8,tolerance=1e-7_dp)
    call scifort_betabinom_fit_f64(3_c_int,4_c_int, &
        data,lower(:4),upper(:4),guess(:4),1_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'betabinom')
    call betabinom_fit(data,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_betabinom_fit_f64(3_c_int,4_c_int, &
        data,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'betabinom')
    call betabinom_fit(idata,lower(:4),upper(:4),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_betabinom_fit_int_f64(3_c_int,4_c_int, &
        idata,lower(:4),upper(:4),guess(:4),0_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'betabinom_int')
    call betabinom_fit(idata,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=8,tolerance=1e-7_dp)
    call scifort_betabinom_fit_int_f64(3_c_int,4_c_int, &
        idata,lower(:4),upper(:4),guess(:4),1_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'betabinom_int')
    call betabinom_fit(idata,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_betabinom_fit_int_f64(3_c_int,4_c_int, &
        idata,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'betabinom_int')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    lower(:4) = [12.0_dp,5.0_dp,4.0_dp,-1.0_dp]
    upper(:4) = [12.0_dp,5.0_dp,4.0_dp,1.0_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call hypergeom_fit(data,lower(:4),upper(:4),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_hypergeom_fit_f64(3_c_int,4_c_int, &
        data,lower(:4),upper(:4),guess(:4),0_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'hypergeom')
    call hypergeom_fit(data,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=8,tolerance=1e-7_dp)
    call scifort_hypergeom_fit_f64(3_c_int,4_c_int, &
        data,lower(:4),upper(:4),guess(:4),1_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'hypergeom')
    call hypergeom_fit(data,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_hypergeom_fit_f64(3_c_int,4_c_int, &
        data,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'hypergeom')
    call hypergeom_fit(idata,lower(:4),upper(:4),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_hypergeom_fit_int_f64(3_c_int,4_c_int, &
        idata,lower(:4),upper(:4),guess(:4),0_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'hypergeom_int')
    call hypergeom_fit(idata,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=8,tolerance=1e-7_dp)
    call scifort_hypergeom_fit_int_f64(3_c_int,4_c_int, &
        idata,lower(:4),upper(:4),guess(:4),1_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'hypergeom_int')
    call hypergeom_fit(idata,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_hypergeom_fit_int_f64(3_c_int,4_c_int, &
        idata,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'hypergeom_int')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    lower(:4) = [12.0_dp,5.0_dp,3.0_dp,-1.0_dp]
    upper(:4) = [12.0_dp,5.0_dp,3.0_dp,1.0_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call nhypergeom_fit(data,lower(:4),upper(:4),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_nhypergeom_fit_f64(3_c_int,4_c_int, &
        data,lower(:4),upper(:4),guess(:4),0_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'nhypergeom')
    call nhypergeom_fit(data,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=8,tolerance=1e-7_dp)
    call scifort_nhypergeom_fit_f64(3_c_int,4_c_int, &
        data,lower(:4),upper(:4),guess(:4),1_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'nhypergeom')
    call nhypergeom_fit(data,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_nhypergeom_fit_f64(3_c_int,4_c_int, &
        data,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'nhypergeom')
    call nhypergeom_fit(idata,lower(:4),upper(:4),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_nhypergeom_fit_int_f64(3_c_int,4_c_int, &
        idata,lower(:4),upper(:4),guess(:4),0_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'nhypergeom_int')
    call nhypergeom_fit(idata,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=8,tolerance=1e-7_dp)
    call scifort_nhypergeom_fit_int_f64(3_c_int,4_c_int, &
        idata,lower(:4),upper(:4),guess(:4),1_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'nhypergeom_int')
    call nhypergeom_fit(idata,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_nhypergeom_fit_int_f64(3_c_int,4_c_int, &
        idata,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'nhypergeom_int')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    lower(:3) = [0.6_dp,5.0_dp,0.0_dp]
    upper(:3) = [0.7999999999999999_dp,5.0_dp,0.0_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call boltzmann_fit(data,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_boltzmann_fit_f64(3_c_int,3_c_int, &
        data,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'boltzmann')
    call boltzmann_fit(data,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_boltzmann_fit_f64(3_c_int,3_c_int, &
        data,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'boltzmann')
    call boltzmann_fit(data,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_boltzmann_fit_f64(3_c_int,3_c_int, &
        data,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'boltzmann')
    call boltzmann_fit(idata,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_boltzmann_fit_int_f64(3_c_int,3_c_int, &
        idata,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'boltzmann_int')
    call boltzmann_fit(idata,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_boltzmann_fit_int_f64(3_c_int,3_c_int, &
        idata,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'boltzmann_int')
    call boltzmann_fit(idata,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_boltzmann_fit_int_f64(3_c_int,3_c_int, &
        idata,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'boltzmann_int')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    lower(:4) = [3.0_dp,1.9_dp,4.0_dp,0.0_dp]
    upper(:4) = [3.0_dp,2.1_dp,4.0_dp,0.0_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call betanbinom_fit(data,lower(:4),upper(:4),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_betanbinom_fit_f64(3_c_int,4_c_int, &
        data,lower(:4),upper(:4),guess(:4),0_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'betanbinom')
    call betanbinom_fit(data,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=8,tolerance=1e-7_dp)
    call scifort_betanbinom_fit_f64(3_c_int,4_c_int, &
        data,lower(:4),upper(:4),guess(:4),1_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'betanbinom')
    call betanbinom_fit(data,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_betanbinom_fit_f64(3_c_int,4_c_int, &
        data,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'betanbinom')
    call betanbinom_fit(idata,lower(:4),upper(:4),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_betanbinom_fit_int_f64(3_c_int,4_c_int, &
        idata,lower(:4),upper(:4),guess(:4),0_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'betanbinom_int')
    call betanbinom_fit(idata,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=8,tolerance=1e-7_dp)
    call scifort_betanbinom_fit_int_f64(3_c_int,4_c_int, &
        idata,lower(:4),upper(:4),guess(:4),1_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'betanbinom_int')
    call betanbinom_fit(idata,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_betanbinom_fit_int_f64(3_c_int,4_c_int, &
        idata,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'betanbinom_int')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    lower(:2) = [1.9_dp,0.0_dp]
    upper(:2) = [2.1_dp,0.0_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call yulesimon_fit(data,lower(:2),upper(:2),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_yulesimon_fit_f64(3_c_int,2_c_int, &
        data,lower(:2),upper(:2),guess(:2),0_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'yulesimon')
    call yulesimon_fit(data,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=8,tolerance=1e-7_dp)
    call scifort_yulesimon_fit_f64(3_c_int,2_c_int, &
        data,lower(:2),upper(:2),guess(:2),1_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'yulesimon')
    call yulesimon_fit(data,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_yulesimon_fit_f64(3_c_int,2_c_int, &
        data,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'yulesimon')
    call yulesimon_fit(idata,lower(:2),upper(:2),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_yulesimon_fit_int_f64(3_c_int,2_c_int, &
        idata,lower(:2),upper(:2),guess(:2),0_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'yulesimon_int')
    call yulesimon_fit(idata,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=8,tolerance=1e-7_dp)
    call scifort_yulesimon_fit_int_f64(3_c_int,2_c_int, &
        idata,lower(:2),upper(:2),guess(:2),1_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'yulesimon_int')
    call yulesimon_fit(idata,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_yulesimon_fit_int_f64(3_c_int,2_c_int, &
        idata,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'yulesimon_int')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    lower(:2) = [1.9_dp,0.0_dp]
    upper(:2) = [2.1_dp,0.0_dp]
    guess(:2) = 0.5_dp*(lower(:2)+upper(:2))
    call zipf_fit(data,lower(:2),upper(:2),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_zipf_fit_f64(3_c_int,2_c_int, &
        data,lower(:2),upper(:2),guess(:2),0_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'zipf')
    call zipf_fit(data,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=8,tolerance=1e-7_dp)
    call scifort_zipf_fit_f64(3_c_int,2_c_int, &
        data,lower(:2),upper(:2),guess(:2),1_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'zipf')
    call zipf_fit(data,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_zipf_fit_f64(3_c_int,2_c_int, &
        data,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'zipf')
    call zipf_fit(idata,lower(:2),upper(:2),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_zipf_fit_int_f64(3_c_int,2_c_int, &
        idata,lower(:2),upper(:2),guess(:2),0_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'zipf_int')
    call zipf_fit(idata,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=8,tolerance=1e-7_dp)
    call scifort_zipf_fit_int_f64(3_c_int,2_c_int, &
        idata,lower(:2),upper(:2),guess(:2),1_c_int,8_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'zipf_int')
    call zipf_fit(idata,lower(:2),upper(:2),expected, &
        guess=guess(:2),max_iter=1,tolerance=1e-7_dp)
    call scifort_zipf_fit_int_f64(3_c_int,2_c_int, &
        idata,lower(:2),upper(:2),guess(:2),1_c_int,1_c_int,1e-7_dp, &
        params(:2),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(2,'zipf_int')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    lower(:3) = [1.9_dp,5.0_dp,0.0_dp]
    upper(:3) = [2.1_dp,5.0_dp,0.0_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call zipfian_fit(data,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_zipfian_fit_f64(3_c_int,3_c_int, &
        data,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'zipfian')
    call zipfian_fit(data,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_zipfian_fit_f64(3_c_int,3_c_int, &
        data,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'zipfian')
    call zipfian_fit(data,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_zipfian_fit_f64(3_c_int,3_c_int, &
        data,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'zipfian')
    call zipfian_fit(idata,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_zipfian_fit_int_f64(3_c_int,3_c_int, &
        idata,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'zipfian_int')
    call zipfian_fit(idata,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_zipfian_fit_int_f64(3_c_int,3_c_int, &
        idata,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'zipfian_int')
    call zipfian_fit(idata,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_zipfian_fit_int_f64(3_c_int,3_c_int, &
        idata,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'zipfian_int')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    lower(:3) = [1.9_dp,3.0_dp,0.0_dp]
    upper(:3) = [2.1_dp,3.0_dp,0.0_dp]
    guess(:3) = 0.5_dp*(lower(:3)+upper(:3))
    call skellam_fit(data,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_skellam_fit_f64(3_c_int,3_c_int, &
        data,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'skellam')
    call skellam_fit(data,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_skellam_fit_f64(3_c_int,3_c_int, &
        data,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'skellam')
    call skellam_fit(data,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_skellam_fit_f64(3_c_int,3_c_int, &
        data,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'skellam')
    call skellam_fit(idata,lower(:3),upper(:3),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_skellam_fit_int_f64(3_c_int,3_c_int, &
        idata,lower(:3),upper(:3),guess(:3),0_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'skellam_int')
    call skellam_fit(idata,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=8,tolerance=1e-7_dp)
    call scifort_skellam_fit_int_f64(3_c_int,3_c_int, &
        idata,lower(:3),upper(:3),guess(:3),1_c_int,8_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'skellam_int')
    call skellam_fit(idata,lower(:3),upper(:3),expected, &
        guess=guess(:3),max_iter=1,tolerance=1e-7_dp)
    call scifort_skellam_fit_int_f64(3_c_int,3_c_int, &
        idata,lower(:3),upper(:3),guess(:3),1_c_int,1_c_int,1e-7_dp, &
        params(:3),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(3,'skellam_int')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    lower(:5) = [12.0_dp,5.0_dp,4.0_dp,1.4_dp,0.0_dp]
    upper(:5) = [12.0_dp,5.0_dp,4.0_dp,1.6_dp,0.0_dp]
    guess(:5) = 0.5_dp*(lower(:5)+upper(:5))
    call nchypergeom_fisher_fit(data,lower(:5),upper(:5),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_nchypergeom_fisher_fit_f64(3_c_int,5_c_int, &
        data,lower(:5),upper(:5),guess(:5),0_c_int,8_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'nchypergeom_fisher')
    call nchypergeom_fisher_fit(data,lower(:5),upper(:5),expected, &
        guess=guess(:5),max_iter=8,tolerance=1e-7_dp)
    call scifort_nchypergeom_fisher_fit_f64(3_c_int,5_c_int, &
        data,lower(:5),upper(:5),guess(:5),1_c_int,8_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'nchypergeom_fisher')
    call nchypergeom_fisher_fit(data,lower(:5),upper(:5),expected, &
        guess=guess(:5),max_iter=1,tolerance=1e-7_dp)
    call scifort_nchypergeom_fisher_fit_f64(3_c_int,5_c_int, &
        data,lower(:5),upper(:5),guess(:5),1_c_int,1_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'nchypergeom_fisher')
    call nchypergeom_fisher_fit(idata,lower(:5),upper(:5),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_nchypergeom_fisher_fit_int_f64(3_c_int,5_c_int, &
        idata,lower(:5),upper(:5),guess(:5),0_c_int,8_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'nchypergeom_fisher_int')
    call nchypergeom_fisher_fit(idata,lower(:5),upper(:5),expected, &
        guess=guess(:5),max_iter=8,tolerance=1e-7_dp)
    call scifort_nchypergeom_fisher_fit_int_f64(3_c_int,5_c_int, &
        idata,lower(:5),upper(:5),guess(:5),1_c_int,8_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'nchypergeom_fisher_int')
    call nchypergeom_fisher_fit(idata,lower(:5),upper(:5),expected, &
        guess=guess(:5),max_iter=1,tolerance=1e-7_dp)
    call scifort_nchypergeom_fisher_fit_int_f64(3_c_int,5_c_int, &
        idata,lower(:5),upper(:5),guess(:5),1_c_int,1_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'nchypergeom_fisher_int')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    lower(:5) = [12.0_dp,5.0_dp,4.0_dp,1.4_dp,0.0_dp]
    upper(:5) = [12.0_dp,5.0_dp,4.0_dp,1.6_dp,0.0_dp]
    guess(:5) = 0.5_dp*(lower(:5)+upper(:5))
    call nchypergeom_wallenius_fit(data,lower(:5),upper(:5),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_nchypergeom_wallenius_fit_f64(3_c_int,5_c_int, &
        data,lower(:5),upper(:5),guess(:5),0_c_int,8_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'nchypergeom_wallenius')
    call nchypergeom_wallenius_fit(data,lower(:5),upper(:5),expected, &
        guess=guess(:5),max_iter=8,tolerance=1e-7_dp)
    call scifort_nchypergeom_wallenius_fit_f64(3_c_int,5_c_int, &
        data,lower(:5),upper(:5),guess(:5),1_c_int,8_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'nchypergeom_wallenius')
    call nchypergeom_wallenius_fit(data,lower(:5),upper(:5),expected, &
        guess=guess(:5),max_iter=1,tolerance=1e-7_dp)
    call scifort_nchypergeom_wallenius_fit_f64(3_c_int,5_c_int, &
        data,lower(:5),upper(:5),guess(:5),1_c_int,1_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'nchypergeom_wallenius')
    call nchypergeom_wallenius_fit(idata,lower(:5),upper(:5),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_nchypergeom_wallenius_fit_int_f64(3_c_int,5_c_int, &
        idata,lower(:5),upper(:5),guess(:5),0_c_int,8_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'nchypergeom_wallenius_int')
    call nchypergeom_wallenius_fit(idata,lower(:5),upper(:5),expected, &
        guess=guess(:5),max_iter=8,tolerance=1e-7_dp)
    call scifort_nchypergeom_wallenius_fit_int_f64(3_c_int,5_c_int, &
        idata,lower(:5),upper(:5),guess(:5),1_c_int,8_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'nchypergeom_wallenius_int')
    call nchypergeom_wallenius_fit(idata,lower(:5),upper(:5),expected, &
        guess=guess(:5),max_iter=1,tolerance=1e-7_dp)
    call scifort_nchypergeom_wallenius_fit_int_f64(3_c_int,5_c_int, &
        idata,lower(:5),upper(:5),guess(:5),1_c_int,1_c_int,1e-7_dp, &
        params(:5),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(5,'nchypergeom_wallenius_int')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    lower(:4) = [0.1_dp,0.4_dp,0.7_dp,0.0_dp]
    upper(:4) = [0.30000000000000004_dp,0.4_dp,0.7_dp,0.0_dp]
    guess(:4) = 0.5_dp*(lower(:4)+upper(:4))
    call poisson_binom_fit(data,lower(:4),upper(:4),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_poisson_binom_fit_f64(3_c_int,4_c_int, &
        data,lower(:4),upper(:4),guess(:4),0_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'poisson_binom')
    call poisson_binom_fit(data,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=8,tolerance=1e-7_dp)
    call scifort_poisson_binom_fit_f64(3_c_int,4_c_int, &
        data,lower(:4),upper(:4),guess(:4),1_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'poisson_binom')
    call poisson_binom_fit(data,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_poisson_binom_fit_f64(3_c_int,4_c_int, &
        data,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'poisson_binom')
    call poisson_binom_fit(idata,lower(:4),upper(:4),expected, &
        max_iter=8,tolerance=1e-7_dp)
    call scifort_poisson_binom_fit_int_f64(3_c_int,4_c_int, &
        idata,lower(:4),upper(:4),guess(:4),0_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'poisson_binom_int')
    call poisson_binom_fit(idata,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=8,tolerance=1e-7_dp)
    call scifort_poisson_binom_fit_int_f64(3_c_int,4_c_int, &
        idata,lower(:4),upper(:4),guess(:4),1_c_int,8_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'poisson_binom_int')
    call poisson_binom_fit(idata,lower(:4),upper(:4),expected, &
        guess=guess(:4),max_iter=1,tolerance=1e-7_dp)
    call scifort_poisson_binom_fit_int_f64(3_c_int,4_c_int, &
        idata,lower(:4),upper(:4),guess(:4),1_c_int,1_c_int,1e-7_dp, &
        params(:4),nllf,iterations,evaluations,fit_status,success,status)
    call check_result(4,'poisson_binom_int')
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
end program test_fit_discrete_c_api
