! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
program test_likelihood_discrete_c_api
    use, intrinsic :: iso_c_binding, only : c_int
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, &
        ieee_positive_inf, ieee_is_nan, ieee_is_negative
    use scifort_kinds, only : dp
    use scifort_likelihood, only : &
        bernoulli_loglikelihood, &
        bernoulli_nnlf, &
        poisson_loglikelihood, &
        poisson_nnlf, &
        geometric_loglikelihood, &
        geometric_nnlf, &
        binomial_loglikelihood, &
        binomial_nnlf, &
        negative_binomial_loglikelihood, &
        negative_binomial_nnlf, &
        randint_loglikelihood, &
        randint_nnlf, &
        planck_loglikelihood, &
        planck_nnlf, &
        dlaplace_loglikelihood, &
        dlaplace_nnlf, &
        logser_loglikelihood, &
        logser_nnlf, &
        betabinom_loglikelihood, &
        betabinom_nnlf, &
        hypergeom_loglikelihood, &
        hypergeom_nnlf, &
        nhypergeom_loglikelihood, &
        nhypergeom_nnlf, &
        boltzmann_loglikelihood, &
        boltzmann_nnlf, &
        betanbinom_loglikelihood, &
        betanbinom_nnlf, &
        yulesimon_loglikelihood, &
        yulesimon_nnlf, &
        zipf_loglikelihood, &
        zipf_nnlf, &
        zipfian_loglikelihood, &
        zipfian_nnlf, &
        skellam_loglikelihood, &
        skellam_nnlf, &
        nchypergeom_fisher_loglikelihood, &
        nchypergeom_fisher_nnlf, &
        nchypergeom_wallenius_loglikelihood, &
        nchypergeom_wallenius_nnlf, &
        poisson_binom_loglikelihood, &
        poisson_binom_nnlf
    use scifort_c_api_generated_discrete_likelihood
    implicit none
    real(dp) :: data(3),probs(3),value,expected
    integer(c_int) :: idata(3),status

    data = [0.0_dp,1.0_dp,1.0_dp]
    idata = int(data,c_int)
    expected = bernoulli_loglikelihood(data(:3), &
        0.4_dp,0.0_dp)
    call scifort_bernoulli_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('bernoulli_loglikelihood:ordinary')
    data = [0.0_dp,1.0_dp,1.0_dp]
    idata = int(data,c_int)
    expected = bernoulli_loglikelihood(data(:0), &
        0.4_dp,0.0_dp)
    call scifort_bernoulli_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.4_dp,0.0_dp,value,status)
    call check_result('bernoulli_loglikelihood:empty')
    data = [0.0_dp,1.0_dp,1.0_dp]
    idata = int(data,c_int)
    expected = bernoulli_loglikelihood(data(:3), &
        -1.0_dp,0.0_dp)
    call scifort_bernoulli_loglikelihood_f64( &
        3_c_int,data(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('bernoulli_loglikelihood:invalid')
    data = [0.0_dp,1.0_dp,1.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = bernoulli_loglikelihood(data(:3), &
        0.4_dp,0.0_dp)
    call scifort_bernoulli_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('bernoulli_loglikelihood:nan')
    data = [0.0_dp,1.0_dp,1.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = bernoulli_loglikelihood(data(:3), &
        0.4_dp,0.0_dp)
    call scifort_bernoulli_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('bernoulli_loglikelihood:infinity')
    data = [0.0_dp,1.0_dp,1.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = bernoulli_loglikelihood(data(:3), &
        0.4_dp,0.0_dp)
    call scifort_bernoulli_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('bernoulli_loglikelihood:fractional')
    data = [0.0_dp,1.0_dp,1.0_dp]
    idata = int(data,c_int)
    expected = bernoulli_nnlf(data(:3), &
        0.4_dp,0.0_dp)
    call scifort_bernoulli_nnlf_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('bernoulli_nnlf:ordinary')
    data = [0.0_dp,1.0_dp,1.0_dp]
    idata = int(data,c_int)
    expected = bernoulli_nnlf(data(:0), &
        0.4_dp,0.0_dp)
    call scifort_bernoulli_nnlf_f64( &
        0_c_int,data(:0), &
        0.4_dp,0.0_dp,value,status)
    call check_result('bernoulli_nnlf:empty')
    data = [0.0_dp,1.0_dp,1.0_dp]
    idata = int(data,c_int)
    expected = bernoulli_nnlf(data(:3), &
        -1.0_dp,0.0_dp)
    call scifort_bernoulli_nnlf_f64( &
        3_c_int,data(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('bernoulli_nnlf:invalid')
    data = [0.0_dp,1.0_dp,1.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = bernoulli_nnlf(data(:3), &
        0.4_dp,0.0_dp)
    call scifort_bernoulli_nnlf_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('bernoulli_nnlf:nan')
    data = [0.0_dp,1.0_dp,1.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = bernoulli_nnlf(data(:3), &
        0.4_dp,0.0_dp)
    call scifort_bernoulli_nnlf_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('bernoulli_nnlf:infinity')
    data = [0.0_dp,1.0_dp,1.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = bernoulli_nnlf(data(:3), &
        0.4_dp,0.0_dp)
    call scifort_bernoulli_nnlf_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('bernoulli_nnlf:fractional')
    data = [0.0_dp,1.0_dp,1.0_dp]
    idata = int(data,c_int)
    expected = bernoulli_loglikelihood(idata(:3), &
        0.4_dp,0.0_dp)
    call scifort_bernoulli_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('bernoulli_loglikelihood_int:ordinary')
    data = [0.0_dp,1.0_dp,1.0_dp]
    idata = int(data,c_int)
    expected = bernoulli_loglikelihood(idata(:0), &
        0.4_dp,0.0_dp)
    call scifort_bernoulli_loglikelihood_int_f64( &
        0_c_int,idata(:0), &
        0.4_dp,0.0_dp,value,status)
    call check_result('bernoulli_loglikelihood_int:empty')
    data = [0.0_dp,1.0_dp,1.0_dp]
    idata = int(data,c_int)
    expected = bernoulli_loglikelihood(idata(:3), &
        -1.0_dp,0.0_dp)
    call scifort_bernoulli_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('bernoulli_loglikelihood_int:invalid')
    data = [0.0_dp,1.0_dp,1.0_dp]
    idata = int(data,c_int)
    expected = bernoulli_nnlf(idata(:3), &
        0.4_dp,0.0_dp)
    call scifort_bernoulli_nnlf_int_f64( &
        3_c_int,idata(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('bernoulli_nnlf_int:ordinary')
    data = [0.0_dp,1.0_dp,1.0_dp]
    idata = int(data,c_int)
    expected = bernoulli_nnlf(idata(:0), &
        0.4_dp,0.0_dp)
    call scifort_bernoulli_nnlf_int_f64( &
        0_c_int,idata(:0), &
        0.4_dp,0.0_dp,value,status)
    call check_result('bernoulli_nnlf_int:empty')
    data = [0.0_dp,1.0_dp,1.0_dp]
    idata = int(data,c_int)
    expected = bernoulli_nnlf(idata(:3), &
        -1.0_dp,0.0_dp)
    call scifort_bernoulli_nnlf_int_f64( &
        3_c_int,idata(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('bernoulli_nnlf_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = poisson_loglikelihood(data(:3), &
        2.0_dp,0.0_dp)
    call scifort_poisson_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('poisson_loglikelihood:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = poisson_loglikelihood(data(:0), &
        2.0_dp,0.0_dp)
    call scifort_poisson_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,value,status)
    call check_result('poisson_loglikelihood:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = poisson_loglikelihood(data(:3), &
        -1.0_dp,0.0_dp)
    call scifort_poisson_loglikelihood_f64( &
        3_c_int,data(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('poisson_loglikelihood:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = poisson_loglikelihood(data(:3), &
        2.0_dp,0.0_dp)
    call scifort_poisson_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('poisson_loglikelihood:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = poisson_loglikelihood(data(:3), &
        2.0_dp,0.0_dp)
    call scifort_poisson_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('poisson_loglikelihood:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = poisson_loglikelihood(data(:3), &
        2.0_dp,0.0_dp)
    call scifort_poisson_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('poisson_loglikelihood:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = poisson_nnlf(data(:3), &
        2.0_dp,0.0_dp)
    call scifort_poisson_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('poisson_nnlf:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = poisson_nnlf(data(:0), &
        2.0_dp,0.0_dp)
    call scifort_poisson_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,value,status)
    call check_result('poisson_nnlf:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = poisson_nnlf(data(:3), &
        -1.0_dp,0.0_dp)
    call scifort_poisson_nnlf_f64( &
        3_c_int,data(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('poisson_nnlf:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = poisson_nnlf(data(:3), &
        2.0_dp,0.0_dp)
    call scifort_poisson_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('poisson_nnlf:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = poisson_nnlf(data(:3), &
        2.0_dp,0.0_dp)
    call scifort_poisson_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('poisson_nnlf:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = poisson_nnlf(data(:3), &
        2.0_dp,0.0_dp)
    call scifort_poisson_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('poisson_nnlf:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = poisson_loglikelihood(idata(:3), &
        2.0_dp,0.0_dp)
    call scifort_poisson_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('poisson_loglikelihood_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = poisson_loglikelihood(idata(:0), &
        2.0_dp,0.0_dp)
    call scifort_poisson_loglikelihood_int_f64( &
        0_c_int,idata(:0), &
        2.0_dp,0.0_dp,value,status)
    call check_result('poisson_loglikelihood_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = poisson_loglikelihood(idata(:3), &
        -1.0_dp,0.0_dp)
    call scifort_poisson_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('poisson_loglikelihood_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = poisson_nnlf(idata(:3), &
        2.0_dp,0.0_dp)
    call scifort_poisson_nnlf_int_f64( &
        3_c_int,idata(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('poisson_nnlf_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = poisson_nnlf(idata(:0), &
        2.0_dp,0.0_dp)
    call scifort_poisson_nnlf_int_f64( &
        0_c_int,idata(:0), &
        2.0_dp,0.0_dp,value,status)
    call check_result('poisson_nnlf_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = poisson_nnlf(idata(:3), &
        -1.0_dp,0.0_dp)
    call scifort_poisson_nnlf_int_f64( &
        3_c_int,idata(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('poisson_nnlf_int:invalid')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = geometric_loglikelihood(data(:3), &
        0.4_dp,0.0_dp)
    call scifort_geometric_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('geometric_loglikelihood:ordinary')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = geometric_loglikelihood(data(:0), &
        0.4_dp,0.0_dp)
    call scifort_geometric_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.4_dp,0.0_dp,value,status)
    call check_result('geometric_loglikelihood:empty')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = geometric_loglikelihood(data(:3), &
        -1.0_dp,0.0_dp)
    call scifort_geometric_loglikelihood_f64( &
        3_c_int,data(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('geometric_loglikelihood:invalid')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = geometric_loglikelihood(data(:3), &
        0.4_dp,0.0_dp)
    call scifort_geometric_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('geometric_loglikelihood:nan')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = geometric_loglikelihood(data(:3), &
        0.4_dp,0.0_dp)
    call scifort_geometric_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('geometric_loglikelihood:infinity')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = geometric_loglikelihood(data(:3), &
        0.4_dp,0.0_dp)
    call scifort_geometric_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('geometric_loglikelihood:fractional')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = geometric_nnlf(data(:3), &
        0.4_dp,0.0_dp)
    call scifort_geometric_nnlf_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('geometric_nnlf:ordinary')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = geometric_nnlf(data(:0), &
        0.4_dp,0.0_dp)
    call scifort_geometric_nnlf_f64( &
        0_c_int,data(:0), &
        0.4_dp,0.0_dp,value,status)
    call check_result('geometric_nnlf:empty')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = geometric_nnlf(data(:3), &
        -1.0_dp,0.0_dp)
    call scifort_geometric_nnlf_f64( &
        3_c_int,data(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('geometric_nnlf:invalid')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = geometric_nnlf(data(:3), &
        0.4_dp,0.0_dp)
    call scifort_geometric_nnlf_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('geometric_nnlf:nan')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = geometric_nnlf(data(:3), &
        0.4_dp,0.0_dp)
    call scifort_geometric_nnlf_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('geometric_nnlf:infinity')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = geometric_nnlf(data(:3), &
        0.4_dp,0.0_dp)
    call scifort_geometric_nnlf_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('geometric_nnlf:fractional')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = geometric_loglikelihood(idata(:3), &
        0.4_dp,0.0_dp)
    call scifort_geometric_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('geometric_loglikelihood_int:ordinary')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = geometric_loglikelihood(idata(:0), &
        0.4_dp,0.0_dp)
    call scifort_geometric_loglikelihood_int_f64( &
        0_c_int,idata(:0), &
        0.4_dp,0.0_dp,value,status)
    call check_result('geometric_loglikelihood_int:empty')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = geometric_loglikelihood(idata(:3), &
        -1.0_dp,0.0_dp)
    call scifort_geometric_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('geometric_loglikelihood_int:invalid')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = geometric_nnlf(idata(:3), &
        0.4_dp,0.0_dp)
    call scifort_geometric_nnlf_int_f64( &
        3_c_int,idata(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('geometric_nnlf_int:ordinary')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = geometric_nnlf(idata(:0), &
        0.4_dp,0.0_dp)
    call scifort_geometric_nnlf_int_f64( &
        0_c_int,idata(:0), &
        0.4_dp,0.0_dp,value,status)
    call check_result('geometric_nnlf_int:empty')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = geometric_nnlf(idata(:3), &
        -1.0_dp,0.0_dp)
    call scifort_geometric_nnlf_int_f64( &
        3_c_int,idata(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('geometric_nnlf_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = binomial_loglikelihood(data(:3), &
        5.0_dp,0.4_dp,0.0_dp)
    call scifort_binomial_loglikelihood_f64( &
        3_c_int,data(:3), &
        5.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('binomial_loglikelihood:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = binomial_loglikelihood(data(:0), &
        5.0_dp,0.4_dp,0.0_dp)
    call scifort_binomial_loglikelihood_f64( &
        0_c_int,data(:0), &
        5.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('binomial_loglikelihood:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = binomial_loglikelihood(data(:3), &
        -1.0_dp,0.4_dp,0.0_dp)
    call scifort_binomial_loglikelihood_f64( &
        3_c_int,data(:3), &
        -1.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('binomial_loglikelihood:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = binomial_loglikelihood(data(:3), &
        5.0_dp,0.4_dp,0.0_dp)
    call scifort_binomial_loglikelihood_f64( &
        3_c_int,data(:3), &
        5.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('binomial_loglikelihood:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = binomial_loglikelihood(data(:3), &
        5.0_dp,0.4_dp,0.0_dp)
    call scifort_binomial_loglikelihood_f64( &
        3_c_int,data(:3), &
        5.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('binomial_loglikelihood:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = binomial_loglikelihood(data(:3), &
        5.0_dp,0.4_dp,0.0_dp)
    call scifort_binomial_loglikelihood_f64( &
        3_c_int,data(:3), &
        5.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('binomial_loglikelihood:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = binomial_nnlf(data(:3), &
        5.0_dp,0.4_dp,0.0_dp)
    call scifort_binomial_nnlf_f64( &
        3_c_int,data(:3), &
        5.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('binomial_nnlf:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = binomial_nnlf(data(:0), &
        5.0_dp,0.4_dp,0.0_dp)
    call scifort_binomial_nnlf_f64( &
        0_c_int,data(:0), &
        5.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('binomial_nnlf:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = binomial_nnlf(data(:3), &
        -1.0_dp,0.4_dp,0.0_dp)
    call scifort_binomial_nnlf_f64( &
        3_c_int,data(:3), &
        -1.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('binomial_nnlf:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = binomial_nnlf(data(:3), &
        5.0_dp,0.4_dp,0.0_dp)
    call scifort_binomial_nnlf_f64( &
        3_c_int,data(:3), &
        5.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('binomial_nnlf:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = binomial_nnlf(data(:3), &
        5.0_dp,0.4_dp,0.0_dp)
    call scifort_binomial_nnlf_f64( &
        3_c_int,data(:3), &
        5.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('binomial_nnlf:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = binomial_nnlf(data(:3), &
        5.0_dp,0.4_dp,0.0_dp)
    call scifort_binomial_nnlf_f64( &
        3_c_int,data(:3), &
        5.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('binomial_nnlf:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = binomial_loglikelihood(idata(:3), &
        5_c_int,0.4_dp,0.0_dp)
    call scifort_binomial_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        5_c_int,0.4_dp,0.0_dp,value,status)
    call check_result('binomial_loglikelihood_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = binomial_loglikelihood(idata(:0), &
        5_c_int,0.4_dp,0.0_dp)
    call scifort_binomial_loglikelihood_int_f64( &
        0_c_int,idata(:0), &
        5_c_int,0.4_dp,0.0_dp,value,status)
    call check_result('binomial_loglikelihood_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = binomial_loglikelihood(idata(:3), &
        -1_c_int,0.4_dp,0.0_dp)
    call scifort_binomial_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        -1_c_int,0.4_dp,0.0_dp,value,status)
    call check_result('binomial_loglikelihood_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = binomial_nnlf(idata(:3), &
        5_c_int,0.4_dp,0.0_dp)
    call scifort_binomial_nnlf_int_f64( &
        3_c_int,idata(:3), &
        5_c_int,0.4_dp,0.0_dp,value,status)
    call check_result('binomial_nnlf_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = binomial_nnlf(idata(:0), &
        5_c_int,0.4_dp,0.0_dp)
    call scifort_binomial_nnlf_int_f64( &
        0_c_int,idata(:0), &
        5_c_int,0.4_dp,0.0_dp,value,status)
    call check_result('binomial_nnlf_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = binomial_nnlf(idata(:3), &
        -1_c_int,0.4_dp,0.0_dp)
    call scifort_binomial_nnlf_int_f64( &
        3_c_int,idata(:3), &
        -1_c_int,0.4_dp,0.0_dp,value,status)
    call check_result('binomial_nnlf_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = negative_binomial_loglikelihood(data(:3), &
        3.0_dp,0.4_dp,0.0_dp)
    call scifort_negative_binomial_loglikelihood_f64( &
        3_c_int,data(:3), &
        3.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('negative_binomial_loglikelihood:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = negative_binomial_loglikelihood(data(:0), &
        3.0_dp,0.4_dp,0.0_dp)
    call scifort_negative_binomial_loglikelihood_f64( &
        0_c_int,data(:0), &
        3.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('negative_binomial_loglikelihood:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = negative_binomial_loglikelihood(data(:3), &
        -1.0_dp,0.4_dp,0.0_dp)
    call scifort_negative_binomial_loglikelihood_f64( &
        3_c_int,data(:3), &
        -1.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('negative_binomial_loglikelihood:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = negative_binomial_loglikelihood(data(:3), &
        3.0_dp,0.4_dp,0.0_dp)
    call scifort_negative_binomial_loglikelihood_f64( &
        3_c_int,data(:3), &
        3.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('negative_binomial_loglikelihood:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = negative_binomial_loglikelihood(data(:3), &
        3.0_dp,0.4_dp,0.0_dp)
    call scifort_negative_binomial_loglikelihood_f64( &
        3_c_int,data(:3), &
        3.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('negative_binomial_loglikelihood:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = negative_binomial_loglikelihood(data(:3), &
        3.0_dp,0.4_dp,0.0_dp)
    call scifort_negative_binomial_loglikelihood_f64( &
        3_c_int,data(:3), &
        3.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('negative_binomial_loglikelihood:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = negative_binomial_nnlf(data(:3), &
        3.0_dp,0.4_dp,0.0_dp)
    call scifort_negative_binomial_nnlf_f64( &
        3_c_int,data(:3), &
        3.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('negative_binomial_nnlf:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = negative_binomial_nnlf(data(:0), &
        3.0_dp,0.4_dp,0.0_dp)
    call scifort_negative_binomial_nnlf_f64( &
        0_c_int,data(:0), &
        3.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('negative_binomial_nnlf:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = negative_binomial_nnlf(data(:3), &
        -1.0_dp,0.4_dp,0.0_dp)
    call scifort_negative_binomial_nnlf_f64( &
        3_c_int,data(:3), &
        -1.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('negative_binomial_nnlf:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = negative_binomial_nnlf(data(:3), &
        3.0_dp,0.4_dp,0.0_dp)
    call scifort_negative_binomial_nnlf_f64( &
        3_c_int,data(:3), &
        3.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('negative_binomial_nnlf:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = negative_binomial_nnlf(data(:3), &
        3.0_dp,0.4_dp,0.0_dp)
    call scifort_negative_binomial_nnlf_f64( &
        3_c_int,data(:3), &
        3.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('negative_binomial_nnlf:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = negative_binomial_nnlf(data(:3), &
        3.0_dp,0.4_dp,0.0_dp)
    call scifort_negative_binomial_nnlf_f64( &
        3_c_int,data(:3), &
        3.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('negative_binomial_nnlf:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = negative_binomial_loglikelihood(idata(:3), &
        3.0_dp,0.4_dp,0.0_dp)
    call scifort_negative_binomial_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        3.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('negative_binomial_loglikelihood_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = negative_binomial_loglikelihood(idata(:0), &
        3.0_dp,0.4_dp,0.0_dp)
    call scifort_negative_binomial_loglikelihood_int_f64( &
        0_c_int,idata(:0), &
        3.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('negative_binomial_loglikelihood_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = negative_binomial_loglikelihood(idata(:3), &
        -1.0_dp,0.4_dp,0.0_dp)
    call scifort_negative_binomial_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        -1.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('negative_binomial_loglikelihood_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = negative_binomial_nnlf(idata(:3), &
        3.0_dp,0.4_dp,0.0_dp)
    call scifort_negative_binomial_nnlf_int_f64( &
        3_c_int,idata(:3), &
        3.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('negative_binomial_nnlf_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = negative_binomial_nnlf(idata(:0), &
        3.0_dp,0.4_dp,0.0_dp)
    call scifort_negative_binomial_nnlf_int_f64( &
        0_c_int,idata(:0), &
        3.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('negative_binomial_nnlf_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = negative_binomial_nnlf(idata(:3), &
        -1.0_dp,0.4_dp,0.0_dp)
    call scifort_negative_binomial_nnlf_int_f64( &
        3_c_int,idata(:3), &
        -1.0_dp,0.4_dp,0.0_dp,value,status)
    call check_result('negative_binomial_nnlf_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = randint_loglikelihood(data(:3), &
        0.0_dp,5.0_dp,0.0_dp)
    call scifort_randint_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,5.0_dp,0.0_dp,value,status)
    call check_result('randint_loglikelihood:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = randint_loglikelihood(data(:0), &
        0.0_dp,5.0_dp,0.0_dp)
    call scifort_randint_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.0_dp,5.0_dp,0.0_dp,value,status)
    call check_result('randint_loglikelihood:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = randint_loglikelihood(data(:3), &
        -1.0_dp,-1.0_dp,0.0_dp)
    call scifort_randint_loglikelihood_f64( &
        3_c_int,data(:3), &
        -1.0_dp,-1.0_dp,0.0_dp,value,status)
    call check_result('randint_loglikelihood:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = randint_loglikelihood(data(:3), &
        0.0_dp,5.0_dp,0.0_dp)
    call scifort_randint_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,5.0_dp,0.0_dp,value,status)
    call check_result('randint_loglikelihood:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = randint_loglikelihood(data(:3), &
        0.0_dp,5.0_dp,0.0_dp)
    call scifort_randint_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,5.0_dp,0.0_dp,value,status)
    call check_result('randint_loglikelihood:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = randint_loglikelihood(data(:3), &
        0.0_dp,5.0_dp,0.0_dp)
    call scifort_randint_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.0_dp,5.0_dp,0.0_dp,value,status)
    call check_result('randint_loglikelihood:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = randint_nnlf(data(:3), &
        0.0_dp,5.0_dp,0.0_dp)
    call scifort_randint_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,5.0_dp,0.0_dp,value,status)
    call check_result('randint_nnlf:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = randint_nnlf(data(:0), &
        0.0_dp,5.0_dp,0.0_dp)
    call scifort_randint_nnlf_f64( &
        0_c_int,data(:0), &
        0.0_dp,5.0_dp,0.0_dp,value,status)
    call check_result('randint_nnlf:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = randint_nnlf(data(:3), &
        -1.0_dp,-1.0_dp,0.0_dp)
    call scifort_randint_nnlf_f64( &
        3_c_int,data(:3), &
        -1.0_dp,-1.0_dp,0.0_dp,value,status)
    call check_result('randint_nnlf:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = randint_nnlf(data(:3), &
        0.0_dp,5.0_dp,0.0_dp)
    call scifort_randint_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,5.0_dp,0.0_dp,value,status)
    call check_result('randint_nnlf:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = randint_nnlf(data(:3), &
        0.0_dp,5.0_dp,0.0_dp)
    call scifort_randint_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,5.0_dp,0.0_dp,value,status)
    call check_result('randint_nnlf:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = randint_nnlf(data(:3), &
        0.0_dp,5.0_dp,0.0_dp)
    call scifort_randint_nnlf_f64( &
        3_c_int,data(:3), &
        0.0_dp,5.0_dp,0.0_dp,value,status)
    call check_result('randint_nnlf:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = randint_loglikelihood(idata(:3), &
        0_c_int,5_c_int,0.0_dp)
    call scifort_randint_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        0_c_int,5_c_int,0.0_dp,value,status)
    call check_result('randint_loglikelihood_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = randint_loglikelihood(idata(:0), &
        0_c_int,5_c_int,0.0_dp)
    call scifort_randint_loglikelihood_int_f64( &
        0_c_int,idata(:0), &
        0_c_int,5_c_int,0.0_dp,value,status)
    call check_result('randint_loglikelihood_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = randint_loglikelihood(idata(:3), &
        -1_c_int,-1_c_int,0.0_dp)
    call scifort_randint_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        -1_c_int,-1_c_int,0.0_dp,value,status)
    call check_result('randint_loglikelihood_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = randint_nnlf(idata(:3), &
        0_c_int,5_c_int,0.0_dp)
    call scifort_randint_nnlf_int_f64( &
        3_c_int,idata(:3), &
        0_c_int,5_c_int,0.0_dp,value,status)
    call check_result('randint_nnlf_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = randint_nnlf(idata(:0), &
        0_c_int,5_c_int,0.0_dp)
    call scifort_randint_nnlf_int_f64( &
        0_c_int,idata(:0), &
        0_c_int,5_c_int,0.0_dp,value,status)
    call check_result('randint_nnlf_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = randint_nnlf(idata(:3), &
        -1_c_int,-1_c_int,0.0_dp)
    call scifort_randint_nnlf_int_f64( &
        3_c_int,idata(:3), &
        -1_c_int,-1_c_int,0.0_dp,value,status)
    call check_result('randint_nnlf_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = planck_loglikelihood(data(:3), &
        0.7_dp,0.0_dp)
    call scifort_planck_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.7_dp,0.0_dp,value,status)
    call check_result('planck_loglikelihood:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = planck_loglikelihood(data(:0), &
        0.7_dp,0.0_dp)
    call scifort_planck_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.7_dp,0.0_dp,value,status)
    call check_result('planck_loglikelihood:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = planck_loglikelihood(data(:3), &
        -1.0_dp,0.0_dp)
    call scifort_planck_loglikelihood_f64( &
        3_c_int,data(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('planck_loglikelihood:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = planck_loglikelihood(data(:3), &
        0.7_dp,0.0_dp)
    call scifort_planck_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.7_dp,0.0_dp,value,status)
    call check_result('planck_loglikelihood:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = planck_loglikelihood(data(:3), &
        0.7_dp,0.0_dp)
    call scifort_planck_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.7_dp,0.0_dp,value,status)
    call check_result('planck_loglikelihood:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = planck_loglikelihood(data(:3), &
        0.7_dp,0.0_dp)
    call scifort_planck_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.7_dp,0.0_dp,value,status)
    call check_result('planck_loglikelihood:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = planck_nnlf(data(:3), &
        0.7_dp,0.0_dp)
    call scifort_planck_nnlf_f64( &
        3_c_int,data(:3), &
        0.7_dp,0.0_dp,value,status)
    call check_result('planck_nnlf:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = planck_nnlf(data(:0), &
        0.7_dp,0.0_dp)
    call scifort_planck_nnlf_f64( &
        0_c_int,data(:0), &
        0.7_dp,0.0_dp,value,status)
    call check_result('planck_nnlf:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = planck_nnlf(data(:3), &
        -1.0_dp,0.0_dp)
    call scifort_planck_nnlf_f64( &
        3_c_int,data(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('planck_nnlf:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = planck_nnlf(data(:3), &
        0.7_dp,0.0_dp)
    call scifort_planck_nnlf_f64( &
        3_c_int,data(:3), &
        0.7_dp,0.0_dp,value,status)
    call check_result('planck_nnlf:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = planck_nnlf(data(:3), &
        0.7_dp,0.0_dp)
    call scifort_planck_nnlf_f64( &
        3_c_int,data(:3), &
        0.7_dp,0.0_dp,value,status)
    call check_result('planck_nnlf:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = planck_nnlf(data(:3), &
        0.7_dp,0.0_dp)
    call scifort_planck_nnlf_f64( &
        3_c_int,data(:3), &
        0.7_dp,0.0_dp,value,status)
    call check_result('planck_nnlf:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = planck_loglikelihood(idata(:3), &
        0.7_dp,0.0_dp)
    call scifort_planck_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        0.7_dp,0.0_dp,value,status)
    call check_result('planck_loglikelihood_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = planck_loglikelihood(idata(:0), &
        0.7_dp,0.0_dp)
    call scifort_planck_loglikelihood_int_f64( &
        0_c_int,idata(:0), &
        0.7_dp,0.0_dp,value,status)
    call check_result('planck_loglikelihood_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = planck_loglikelihood(idata(:3), &
        -1.0_dp,0.0_dp)
    call scifort_planck_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('planck_loglikelihood_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = planck_nnlf(idata(:3), &
        0.7_dp,0.0_dp)
    call scifort_planck_nnlf_int_f64( &
        3_c_int,idata(:3), &
        0.7_dp,0.0_dp,value,status)
    call check_result('planck_nnlf_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = planck_nnlf(idata(:0), &
        0.7_dp,0.0_dp)
    call scifort_planck_nnlf_int_f64( &
        0_c_int,idata(:0), &
        0.7_dp,0.0_dp,value,status)
    call check_result('planck_nnlf_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = planck_nnlf(idata(:3), &
        -1.0_dp,0.0_dp)
    call scifort_planck_nnlf_int_f64( &
        3_c_int,idata(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('planck_nnlf_int:invalid')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = dlaplace_loglikelihood(data(:3), &
        0.7_dp,0.0_dp)
    call scifort_dlaplace_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.7_dp,0.0_dp,value,status)
    call check_result('dlaplace_loglikelihood:ordinary')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = dlaplace_loglikelihood(data(:0), &
        0.7_dp,0.0_dp)
    call scifort_dlaplace_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.7_dp,0.0_dp,value,status)
    call check_result('dlaplace_loglikelihood:empty')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = dlaplace_loglikelihood(data(:3), &
        -1.0_dp,0.0_dp)
    call scifort_dlaplace_loglikelihood_f64( &
        3_c_int,data(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('dlaplace_loglikelihood:invalid')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = dlaplace_loglikelihood(data(:3), &
        0.7_dp,0.0_dp)
    call scifort_dlaplace_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.7_dp,0.0_dp,value,status)
    call check_result('dlaplace_loglikelihood:nan')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = dlaplace_loglikelihood(data(:3), &
        0.7_dp,0.0_dp)
    call scifort_dlaplace_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.7_dp,0.0_dp,value,status)
    call check_result('dlaplace_loglikelihood:infinity')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = dlaplace_loglikelihood(data(:3), &
        0.7_dp,0.0_dp)
    call scifort_dlaplace_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.7_dp,0.0_dp,value,status)
    call check_result('dlaplace_loglikelihood:fractional')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = dlaplace_nnlf(data(:3), &
        0.7_dp,0.0_dp)
    call scifort_dlaplace_nnlf_f64( &
        3_c_int,data(:3), &
        0.7_dp,0.0_dp,value,status)
    call check_result('dlaplace_nnlf:ordinary')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = dlaplace_nnlf(data(:0), &
        0.7_dp,0.0_dp)
    call scifort_dlaplace_nnlf_f64( &
        0_c_int,data(:0), &
        0.7_dp,0.0_dp,value,status)
    call check_result('dlaplace_nnlf:empty')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = dlaplace_nnlf(data(:3), &
        -1.0_dp,0.0_dp)
    call scifort_dlaplace_nnlf_f64( &
        3_c_int,data(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('dlaplace_nnlf:invalid')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = dlaplace_nnlf(data(:3), &
        0.7_dp,0.0_dp)
    call scifort_dlaplace_nnlf_f64( &
        3_c_int,data(:3), &
        0.7_dp,0.0_dp,value,status)
    call check_result('dlaplace_nnlf:nan')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = dlaplace_nnlf(data(:3), &
        0.7_dp,0.0_dp)
    call scifort_dlaplace_nnlf_f64( &
        3_c_int,data(:3), &
        0.7_dp,0.0_dp,value,status)
    call check_result('dlaplace_nnlf:infinity')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = dlaplace_nnlf(data(:3), &
        0.7_dp,0.0_dp)
    call scifort_dlaplace_nnlf_f64( &
        3_c_int,data(:3), &
        0.7_dp,0.0_dp,value,status)
    call check_result('dlaplace_nnlf:fractional')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = dlaplace_loglikelihood(idata(:3), &
        0.7_dp,0.0_dp)
    call scifort_dlaplace_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        0.7_dp,0.0_dp,value,status)
    call check_result('dlaplace_loglikelihood_int:ordinary')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = dlaplace_loglikelihood(idata(:0), &
        0.7_dp,0.0_dp)
    call scifort_dlaplace_loglikelihood_int_f64( &
        0_c_int,idata(:0), &
        0.7_dp,0.0_dp,value,status)
    call check_result('dlaplace_loglikelihood_int:empty')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = dlaplace_loglikelihood(idata(:3), &
        -1.0_dp,0.0_dp)
    call scifort_dlaplace_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('dlaplace_loglikelihood_int:invalid')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = dlaplace_nnlf(idata(:3), &
        0.7_dp,0.0_dp)
    call scifort_dlaplace_nnlf_int_f64( &
        3_c_int,idata(:3), &
        0.7_dp,0.0_dp,value,status)
    call check_result('dlaplace_nnlf_int:ordinary')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = dlaplace_nnlf(idata(:0), &
        0.7_dp,0.0_dp)
    call scifort_dlaplace_nnlf_int_f64( &
        0_c_int,idata(:0), &
        0.7_dp,0.0_dp,value,status)
    call check_result('dlaplace_nnlf_int:empty')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = dlaplace_nnlf(idata(:3), &
        -1.0_dp,0.0_dp)
    call scifort_dlaplace_nnlf_int_f64( &
        3_c_int,idata(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('dlaplace_nnlf_int:invalid')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = logser_loglikelihood(data(:3), &
        0.4_dp,0.0_dp)
    call scifort_logser_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('logser_loglikelihood:ordinary')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = logser_loglikelihood(data(:0), &
        0.4_dp,0.0_dp)
    call scifort_logser_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.4_dp,0.0_dp,value,status)
    call check_result('logser_loglikelihood:empty')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = logser_loglikelihood(data(:3), &
        -1.0_dp,0.0_dp)
    call scifort_logser_loglikelihood_f64( &
        3_c_int,data(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('logser_loglikelihood:invalid')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = logser_loglikelihood(data(:3), &
        0.4_dp,0.0_dp)
    call scifort_logser_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('logser_loglikelihood:nan')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = logser_loglikelihood(data(:3), &
        0.4_dp,0.0_dp)
    call scifort_logser_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('logser_loglikelihood:infinity')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = logser_loglikelihood(data(:3), &
        0.4_dp,0.0_dp)
    call scifort_logser_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('logser_loglikelihood:fractional')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = logser_nnlf(data(:3), &
        0.4_dp,0.0_dp)
    call scifort_logser_nnlf_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('logser_nnlf:ordinary')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = logser_nnlf(data(:0), &
        0.4_dp,0.0_dp)
    call scifort_logser_nnlf_f64( &
        0_c_int,data(:0), &
        0.4_dp,0.0_dp,value,status)
    call check_result('logser_nnlf:empty')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = logser_nnlf(data(:3), &
        -1.0_dp,0.0_dp)
    call scifort_logser_nnlf_f64( &
        3_c_int,data(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('logser_nnlf:invalid')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = logser_nnlf(data(:3), &
        0.4_dp,0.0_dp)
    call scifort_logser_nnlf_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('logser_nnlf:nan')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = logser_nnlf(data(:3), &
        0.4_dp,0.0_dp)
    call scifort_logser_nnlf_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('logser_nnlf:infinity')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = logser_nnlf(data(:3), &
        0.4_dp,0.0_dp)
    call scifort_logser_nnlf_f64( &
        3_c_int,data(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('logser_nnlf:fractional')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = logser_loglikelihood(idata(:3), &
        0.4_dp,0.0_dp)
    call scifort_logser_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('logser_loglikelihood_int:ordinary')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = logser_loglikelihood(idata(:0), &
        0.4_dp,0.0_dp)
    call scifort_logser_loglikelihood_int_f64( &
        0_c_int,idata(:0), &
        0.4_dp,0.0_dp,value,status)
    call check_result('logser_loglikelihood_int:empty')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = logser_loglikelihood(idata(:3), &
        -1.0_dp,0.0_dp)
    call scifort_logser_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('logser_loglikelihood_int:invalid')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = logser_nnlf(idata(:3), &
        0.4_dp,0.0_dp)
    call scifort_logser_nnlf_int_f64( &
        3_c_int,idata(:3), &
        0.4_dp,0.0_dp,value,status)
    call check_result('logser_nnlf_int:ordinary')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = logser_nnlf(idata(:0), &
        0.4_dp,0.0_dp)
    call scifort_logser_nnlf_int_f64( &
        0_c_int,idata(:0), &
        0.4_dp,0.0_dp,value,status)
    call check_result('logser_nnlf_int:empty')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = logser_nnlf(idata(:3), &
        -1.0_dp,0.0_dp)
    call scifort_logser_nnlf_int_f64( &
        3_c_int,idata(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('logser_nnlf_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = betabinom_loglikelihood(data(:3), &
        5.0_dp,2.0_dp,3.0_dp,0.0_dp)
    call scifort_betabinom_loglikelihood_f64( &
        3_c_int,data(:3), &
        5.0_dp,2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('betabinom_loglikelihood:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = betabinom_loglikelihood(data(:0), &
        5.0_dp,2.0_dp,3.0_dp,0.0_dp)
    call scifort_betabinom_loglikelihood_f64( &
        0_c_int,data(:0), &
        5.0_dp,2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('betabinom_loglikelihood:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = betabinom_loglikelihood(data(:3), &
        -1.0_dp,2.0_dp,3.0_dp,0.0_dp)
    call scifort_betabinom_loglikelihood_f64( &
        3_c_int,data(:3), &
        -1.0_dp,2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('betabinom_loglikelihood:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = betabinom_loglikelihood(data(:3), &
        5.0_dp,2.0_dp,3.0_dp,0.0_dp)
    call scifort_betabinom_loglikelihood_f64( &
        3_c_int,data(:3), &
        5.0_dp,2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('betabinom_loglikelihood:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = betabinom_loglikelihood(data(:3), &
        5.0_dp,2.0_dp,3.0_dp,0.0_dp)
    call scifort_betabinom_loglikelihood_f64( &
        3_c_int,data(:3), &
        5.0_dp,2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('betabinom_loglikelihood:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = betabinom_loglikelihood(data(:3), &
        5.0_dp,2.0_dp,3.0_dp,0.0_dp)
    call scifort_betabinom_loglikelihood_f64( &
        3_c_int,data(:3), &
        5.0_dp,2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('betabinom_loglikelihood:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = betabinom_nnlf(data(:3), &
        5.0_dp,2.0_dp,3.0_dp,0.0_dp)
    call scifort_betabinom_nnlf_f64( &
        3_c_int,data(:3), &
        5.0_dp,2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('betabinom_nnlf:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = betabinom_nnlf(data(:0), &
        5.0_dp,2.0_dp,3.0_dp,0.0_dp)
    call scifort_betabinom_nnlf_f64( &
        0_c_int,data(:0), &
        5.0_dp,2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('betabinom_nnlf:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = betabinom_nnlf(data(:3), &
        -1.0_dp,2.0_dp,3.0_dp,0.0_dp)
    call scifort_betabinom_nnlf_f64( &
        3_c_int,data(:3), &
        -1.0_dp,2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('betabinom_nnlf:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = betabinom_nnlf(data(:3), &
        5.0_dp,2.0_dp,3.0_dp,0.0_dp)
    call scifort_betabinom_nnlf_f64( &
        3_c_int,data(:3), &
        5.0_dp,2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('betabinom_nnlf:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = betabinom_nnlf(data(:3), &
        5.0_dp,2.0_dp,3.0_dp,0.0_dp)
    call scifort_betabinom_nnlf_f64( &
        3_c_int,data(:3), &
        5.0_dp,2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('betabinom_nnlf:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = betabinom_nnlf(data(:3), &
        5.0_dp,2.0_dp,3.0_dp,0.0_dp)
    call scifort_betabinom_nnlf_f64( &
        3_c_int,data(:3), &
        5.0_dp,2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('betabinom_nnlf:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = betabinom_loglikelihood(idata(:3), &
        5_c_int,2.0_dp,3.0_dp,0.0_dp)
    call scifort_betabinom_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        5_c_int,2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('betabinom_loglikelihood_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = betabinom_loglikelihood(idata(:0), &
        5_c_int,2.0_dp,3.0_dp,0.0_dp)
    call scifort_betabinom_loglikelihood_int_f64( &
        0_c_int,idata(:0), &
        5_c_int,2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('betabinom_loglikelihood_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = betabinom_loglikelihood(idata(:3), &
        -1_c_int,2.0_dp,3.0_dp,0.0_dp)
    call scifort_betabinom_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        -1_c_int,2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('betabinom_loglikelihood_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = betabinom_nnlf(idata(:3), &
        5_c_int,2.0_dp,3.0_dp,0.0_dp)
    call scifort_betabinom_nnlf_int_f64( &
        3_c_int,idata(:3), &
        5_c_int,2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('betabinom_nnlf_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = betabinom_nnlf(idata(:0), &
        5_c_int,2.0_dp,3.0_dp,0.0_dp)
    call scifort_betabinom_nnlf_int_f64( &
        0_c_int,idata(:0), &
        5_c_int,2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('betabinom_nnlf_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = betabinom_nnlf(idata(:3), &
        -1_c_int,2.0_dp,3.0_dp,0.0_dp)
    call scifort_betabinom_nnlf_int_f64( &
        3_c_int,idata(:3), &
        -1_c_int,2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('betabinom_nnlf_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = hypergeom_loglikelihood(data(:3), &
        12.0_dp,5.0_dp,4.0_dp,0.0_dp)
    call scifort_hypergeom_loglikelihood_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('hypergeom_loglikelihood:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = hypergeom_loglikelihood(data(:0), &
        12.0_dp,5.0_dp,4.0_dp,0.0_dp)
    call scifort_hypergeom_loglikelihood_f64( &
        0_c_int,data(:0), &
        12.0_dp,5.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('hypergeom_loglikelihood:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = hypergeom_loglikelihood(data(:3), &
        -1.0_dp,5.0_dp,4.0_dp,0.0_dp)
    call scifort_hypergeom_loglikelihood_f64( &
        3_c_int,data(:3), &
        -1.0_dp,5.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('hypergeom_loglikelihood:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = hypergeom_loglikelihood(data(:3), &
        12.0_dp,5.0_dp,4.0_dp,0.0_dp)
    call scifort_hypergeom_loglikelihood_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('hypergeom_loglikelihood:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = hypergeom_loglikelihood(data(:3), &
        12.0_dp,5.0_dp,4.0_dp,0.0_dp)
    call scifort_hypergeom_loglikelihood_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('hypergeom_loglikelihood:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = hypergeom_loglikelihood(data(:3), &
        12.0_dp,5.0_dp,4.0_dp,0.0_dp)
    call scifort_hypergeom_loglikelihood_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('hypergeom_loglikelihood:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = hypergeom_nnlf(data(:3), &
        12.0_dp,5.0_dp,4.0_dp,0.0_dp)
    call scifort_hypergeom_nnlf_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('hypergeom_nnlf:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = hypergeom_nnlf(data(:0), &
        12.0_dp,5.0_dp,4.0_dp,0.0_dp)
    call scifort_hypergeom_nnlf_f64( &
        0_c_int,data(:0), &
        12.0_dp,5.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('hypergeom_nnlf:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = hypergeom_nnlf(data(:3), &
        -1.0_dp,5.0_dp,4.0_dp,0.0_dp)
    call scifort_hypergeom_nnlf_f64( &
        3_c_int,data(:3), &
        -1.0_dp,5.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('hypergeom_nnlf:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = hypergeom_nnlf(data(:3), &
        12.0_dp,5.0_dp,4.0_dp,0.0_dp)
    call scifort_hypergeom_nnlf_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('hypergeom_nnlf:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = hypergeom_nnlf(data(:3), &
        12.0_dp,5.0_dp,4.0_dp,0.0_dp)
    call scifort_hypergeom_nnlf_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('hypergeom_nnlf:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = hypergeom_nnlf(data(:3), &
        12.0_dp,5.0_dp,4.0_dp,0.0_dp)
    call scifort_hypergeom_nnlf_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('hypergeom_nnlf:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = hypergeom_loglikelihood(idata(:3), &
        12_c_int,5_c_int,4_c_int,0.0_dp)
    call scifort_hypergeom_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        12_c_int,5_c_int,4_c_int,0.0_dp,value,status)
    call check_result('hypergeom_loglikelihood_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = hypergeom_loglikelihood(idata(:0), &
        12_c_int,5_c_int,4_c_int,0.0_dp)
    call scifort_hypergeom_loglikelihood_int_f64( &
        0_c_int,idata(:0), &
        12_c_int,5_c_int,4_c_int,0.0_dp,value,status)
    call check_result('hypergeom_loglikelihood_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = hypergeom_loglikelihood(idata(:3), &
        -1_c_int,5_c_int,4_c_int,0.0_dp)
    call scifort_hypergeom_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        -1_c_int,5_c_int,4_c_int,0.0_dp,value,status)
    call check_result('hypergeom_loglikelihood_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = hypergeom_nnlf(idata(:3), &
        12_c_int,5_c_int,4_c_int,0.0_dp)
    call scifort_hypergeom_nnlf_int_f64( &
        3_c_int,idata(:3), &
        12_c_int,5_c_int,4_c_int,0.0_dp,value,status)
    call check_result('hypergeom_nnlf_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = hypergeom_nnlf(idata(:0), &
        12_c_int,5_c_int,4_c_int,0.0_dp)
    call scifort_hypergeom_nnlf_int_f64( &
        0_c_int,idata(:0), &
        12_c_int,5_c_int,4_c_int,0.0_dp,value,status)
    call check_result('hypergeom_nnlf_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = hypergeom_nnlf(idata(:3), &
        -1_c_int,5_c_int,4_c_int,0.0_dp)
    call scifort_hypergeom_nnlf_int_f64( &
        3_c_int,idata(:3), &
        -1_c_int,5_c_int,4_c_int,0.0_dp,value,status)
    call check_result('hypergeom_nnlf_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nhypergeom_loglikelihood(data(:3), &
        12.0_dp,5.0_dp,3.0_dp,0.0_dp)
    call scifort_nhypergeom_loglikelihood_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('nhypergeom_loglikelihood:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nhypergeom_loglikelihood(data(:0), &
        12.0_dp,5.0_dp,3.0_dp,0.0_dp)
    call scifort_nhypergeom_loglikelihood_f64( &
        0_c_int,data(:0), &
        12.0_dp,5.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('nhypergeom_loglikelihood:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nhypergeom_loglikelihood(data(:3), &
        -1.0_dp,5.0_dp,3.0_dp,0.0_dp)
    call scifort_nhypergeom_loglikelihood_f64( &
        3_c_int,data(:3), &
        -1.0_dp,5.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('nhypergeom_loglikelihood:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = nhypergeom_loglikelihood(data(:3), &
        12.0_dp,5.0_dp,3.0_dp,0.0_dp)
    call scifort_nhypergeom_loglikelihood_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('nhypergeom_loglikelihood:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = nhypergeom_loglikelihood(data(:3), &
        12.0_dp,5.0_dp,3.0_dp,0.0_dp)
    call scifort_nhypergeom_loglikelihood_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('nhypergeom_loglikelihood:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = nhypergeom_loglikelihood(data(:3), &
        12.0_dp,5.0_dp,3.0_dp,0.0_dp)
    call scifort_nhypergeom_loglikelihood_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('nhypergeom_loglikelihood:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nhypergeom_nnlf(data(:3), &
        12.0_dp,5.0_dp,3.0_dp,0.0_dp)
    call scifort_nhypergeom_nnlf_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('nhypergeom_nnlf:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nhypergeom_nnlf(data(:0), &
        12.0_dp,5.0_dp,3.0_dp,0.0_dp)
    call scifort_nhypergeom_nnlf_f64( &
        0_c_int,data(:0), &
        12.0_dp,5.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('nhypergeom_nnlf:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nhypergeom_nnlf(data(:3), &
        -1.0_dp,5.0_dp,3.0_dp,0.0_dp)
    call scifort_nhypergeom_nnlf_f64( &
        3_c_int,data(:3), &
        -1.0_dp,5.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('nhypergeom_nnlf:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = nhypergeom_nnlf(data(:3), &
        12.0_dp,5.0_dp,3.0_dp,0.0_dp)
    call scifort_nhypergeom_nnlf_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('nhypergeom_nnlf:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = nhypergeom_nnlf(data(:3), &
        12.0_dp,5.0_dp,3.0_dp,0.0_dp)
    call scifort_nhypergeom_nnlf_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('nhypergeom_nnlf:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = nhypergeom_nnlf(data(:3), &
        12.0_dp,5.0_dp,3.0_dp,0.0_dp)
    call scifort_nhypergeom_nnlf_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('nhypergeom_nnlf:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nhypergeom_loglikelihood(idata(:3), &
        12_c_int,5_c_int,3_c_int,0.0_dp)
    call scifort_nhypergeom_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        12_c_int,5_c_int,3_c_int,0.0_dp,value,status)
    call check_result('nhypergeom_loglikelihood_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nhypergeom_loglikelihood(idata(:0), &
        12_c_int,5_c_int,3_c_int,0.0_dp)
    call scifort_nhypergeom_loglikelihood_int_f64( &
        0_c_int,idata(:0), &
        12_c_int,5_c_int,3_c_int,0.0_dp,value,status)
    call check_result('nhypergeom_loglikelihood_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nhypergeom_loglikelihood(idata(:3), &
        -1_c_int,5_c_int,3_c_int,0.0_dp)
    call scifort_nhypergeom_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        -1_c_int,5_c_int,3_c_int,0.0_dp,value,status)
    call check_result('nhypergeom_loglikelihood_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nhypergeom_nnlf(idata(:3), &
        12_c_int,5_c_int,3_c_int,0.0_dp)
    call scifort_nhypergeom_nnlf_int_f64( &
        3_c_int,idata(:3), &
        12_c_int,5_c_int,3_c_int,0.0_dp,value,status)
    call check_result('nhypergeom_nnlf_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nhypergeom_nnlf(idata(:0), &
        12_c_int,5_c_int,3_c_int,0.0_dp)
    call scifort_nhypergeom_nnlf_int_f64( &
        0_c_int,idata(:0), &
        12_c_int,5_c_int,3_c_int,0.0_dp,value,status)
    call check_result('nhypergeom_nnlf_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nhypergeom_nnlf(idata(:3), &
        -1_c_int,5_c_int,3_c_int,0.0_dp)
    call scifort_nhypergeom_nnlf_int_f64( &
        3_c_int,idata(:3), &
        -1_c_int,5_c_int,3_c_int,0.0_dp,value,status)
    call check_result('nhypergeom_nnlf_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = boltzmann_loglikelihood(data(:3), &
        0.7_dp,5.0_dp,0.0_dp)
    call scifort_boltzmann_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.7_dp,5.0_dp,0.0_dp,value,status)
    call check_result('boltzmann_loglikelihood:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = boltzmann_loglikelihood(data(:0), &
        0.7_dp,5.0_dp,0.0_dp)
    call scifort_boltzmann_loglikelihood_f64( &
        0_c_int,data(:0), &
        0.7_dp,5.0_dp,0.0_dp,value,status)
    call check_result('boltzmann_loglikelihood:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = boltzmann_loglikelihood(data(:3), &
        -1.0_dp,5.0_dp,0.0_dp)
    call scifort_boltzmann_loglikelihood_f64( &
        3_c_int,data(:3), &
        -1.0_dp,5.0_dp,0.0_dp,value,status)
    call check_result('boltzmann_loglikelihood:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = boltzmann_loglikelihood(data(:3), &
        0.7_dp,5.0_dp,0.0_dp)
    call scifort_boltzmann_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.7_dp,5.0_dp,0.0_dp,value,status)
    call check_result('boltzmann_loglikelihood:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = boltzmann_loglikelihood(data(:3), &
        0.7_dp,5.0_dp,0.0_dp)
    call scifort_boltzmann_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.7_dp,5.0_dp,0.0_dp,value,status)
    call check_result('boltzmann_loglikelihood:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = boltzmann_loglikelihood(data(:3), &
        0.7_dp,5.0_dp,0.0_dp)
    call scifort_boltzmann_loglikelihood_f64( &
        3_c_int,data(:3), &
        0.7_dp,5.0_dp,0.0_dp,value,status)
    call check_result('boltzmann_loglikelihood:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = boltzmann_nnlf(data(:3), &
        0.7_dp,5.0_dp,0.0_dp)
    call scifort_boltzmann_nnlf_f64( &
        3_c_int,data(:3), &
        0.7_dp,5.0_dp,0.0_dp,value,status)
    call check_result('boltzmann_nnlf:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = boltzmann_nnlf(data(:0), &
        0.7_dp,5.0_dp,0.0_dp)
    call scifort_boltzmann_nnlf_f64( &
        0_c_int,data(:0), &
        0.7_dp,5.0_dp,0.0_dp,value,status)
    call check_result('boltzmann_nnlf:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = boltzmann_nnlf(data(:3), &
        -1.0_dp,5.0_dp,0.0_dp)
    call scifort_boltzmann_nnlf_f64( &
        3_c_int,data(:3), &
        -1.0_dp,5.0_dp,0.0_dp,value,status)
    call check_result('boltzmann_nnlf:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = boltzmann_nnlf(data(:3), &
        0.7_dp,5.0_dp,0.0_dp)
    call scifort_boltzmann_nnlf_f64( &
        3_c_int,data(:3), &
        0.7_dp,5.0_dp,0.0_dp,value,status)
    call check_result('boltzmann_nnlf:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = boltzmann_nnlf(data(:3), &
        0.7_dp,5.0_dp,0.0_dp)
    call scifort_boltzmann_nnlf_f64( &
        3_c_int,data(:3), &
        0.7_dp,5.0_dp,0.0_dp,value,status)
    call check_result('boltzmann_nnlf:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = boltzmann_nnlf(data(:3), &
        0.7_dp,5.0_dp,0.0_dp)
    call scifort_boltzmann_nnlf_f64( &
        3_c_int,data(:3), &
        0.7_dp,5.0_dp,0.0_dp,value,status)
    call check_result('boltzmann_nnlf:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = boltzmann_loglikelihood(idata(:3), &
        0.7_dp,5_c_int,0.0_dp)
    call scifort_boltzmann_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        0.7_dp,5_c_int,0.0_dp,value,status)
    call check_result('boltzmann_loglikelihood_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = boltzmann_loglikelihood(idata(:0), &
        0.7_dp,5_c_int,0.0_dp)
    call scifort_boltzmann_loglikelihood_int_f64( &
        0_c_int,idata(:0), &
        0.7_dp,5_c_int,0.0_dp,value,status)
    call check_result('boltzmann_loglikelihood_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = boltzmann_loglikelihood(idata(:3), &
        -1.0_dp,5_c_int,0.0_dp)
    call scifort_boltzmann_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        -1.0_dp,5_c_int,0.0_dp,value,status)
    call check_result('boltzmann_loglikelihood_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = boltzmann_nnlf(idata(:3), &
        0.7_dp,5_c_int,0.0_dp)
    call scifort_boltzmann_nnlf_int_f64( &
        3_c_int,idata(:3), &
        0.7_dp,5_c_int,0.0_dp,value,status)
    call check_result('boltzmann_nnlf_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = boltzmann_nnlf(idata(:0), &
        0.7_dp,5_c_int,0.0_dp)
    call scifort_boltzmann_nnlf_int_f64( &
        0_c_int,idata(:0), &
        0.7_dp,5_c_int,0.0_dp,value,status)
    call check_result('boltzmann_nnlf_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = boltzmann_nnlf(idata(:3), &
        -1.0_dp,5_c_int,0.0_dp)
    call scifort_boltzmann_nnlf_int_f64( &
        3_c_int,idata(:3), &
        -1.0_dp,5_c_int,0.0_dp,value,status)
    call check_result('boltzmann_nnlf_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = betanbinom_loglikelihood(data(:3), &
        3.0_dp,2.0_dp,4.0_dp,0.0_dp)
    call scifort_betanbinom_loglikelihood_f64( &
        3_c_int,data(:3), &
        3.0_dp,2.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('betanbinom_loglikelihood:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = betanbinom_loglikelihood(data(:0), &
        3.0_dp,2.0_dp,4.0_dp,0.0_dp)
    call scifort_betanbinom_loglikelihood_f64( &
        0_c_int,data(:0), &
        3.0_dp,2.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('betanbinom_loglikelihood:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = betanbinom_loglikelihood(data(:3), &
        -1.0_dp,2.0_dp,4.0_dp,0.0_dp)
    call scifort_betanbinom_loglikelihood_f64( &
        3_c_int,data(:3), &
        -1.0_dp,2.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('betanbinom_loglikelihood:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = betanbinom_loglikelihood(data(:3), &
        3.0_dp,2.0_dp,4.0_dp,0.0_dp)
    call scifort_betanbinom_loglikelihood_f64( &
        3_c_int,data(:3), &
        3.0_dp,2.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('betanbinom_loglikelihood:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = betanbinom_loglikelihood(data(:3), &
        3.0_dp,2.0_dp,4.0_dp,0.0_dp)
    call scifort_betanbinom_loglikelihood_f64( &
        3_c_int,data(:3), &
        3.0_dp,2.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('betanbinom_loglikelihood:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = betanbinom_loglikelihood(data(:3), &
        3.0_dp,2.0_dp,4.0_dp,0.0_dp)
    call scifort_betanbinom_loglikelihood_f64( &
        3_c_int,data(:3), &
        3.0_dp,2.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('betanbinom_loglikelihood:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = betanbinom_nnlf(data(:3), &
        3.0_dp,2.0_dp,4.0_dp,0.0_dp)
    call scifort_betanbinom_nnlf_f64( &
        3_c_int,data(:3), &
        3.0_dp,2.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('betanbinom_nnlf:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = betanbinom_nnlf(data(:0), &
        3.0_dp,2.0_dp,4.0_dp,0.0_dp)
    call scifort_betanbinom_nnlf_f64( &
        0_c_int,data(:0), &
        3.0_dp,2.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('betanbinom_nnlf:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = betanbinom_nnlf(data(:3), &
        -1.0_dp,2.0_dp,4.0_dp,0.0_dp)
    call scifort_betanbinom_nnlf_f64( &
        3_c_int,data(:3), &
        -1.0_dp,2.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('betanbinom_nnlf:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = betanbinom_nnlf(data(:3), &
        3.0_dp,2.0_dp,4.0_dp,0.0_dp)
    call scifort_betanbinom_nnlf_f64( &
        3_c_int,data(:3), &
        3.0_dp,2.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('betanbinom_nnlf:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = betanbinom_nnlf(data(:3), &
        3.0_dp,2.0_dp,4.0_dp,0.0_dp)
    call scifort_betanbinom_nnlf_f64( &
        3_c_int,data(:3), &
        3.0_dp,2.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('betanbinom_nnlf:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = betanbinom_nnlf(data(:3), &
        3.0_dp,2.0_dp,4.0_dp,0.0_dp)
    call scifort_betanbinom_nnlf_f64( &
        3_c_int,data(:3), &
        3.0_dp,2.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('betanbinom_nnlf:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = betanbinom_loglikelihood(idata(:3), &
        3_c_int,2.0_dp,4.0_dp,0.0_dp)
    call scifort_betanbinom_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        3_c_int,2.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('betanbinom_loglikelihood_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = betanbinom_loglikelihood(idata(:0), &
        3_c_int,2.0_dp,4.0_dp,0.0_dp)
    call scifort_betanbinom_loglikelihood_int_f64( &
        0_c_int,idata(:0), &
        3_c_int,2.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('betanbinom_loglikelihood_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = betanbinom_loglikelihood(idata(:3), &
        -1_c_int,2.0_dp,4.0_dp,0.0_dp)
    call scifort_betanbinom_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        -1_c_int,2.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('betanbinom_loglikelihood_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = betanbinom_nnlf(idata(:3), &
        3_c_int,2.0_dp,4.0_dp,0.0_dp)
    call scifort_betanbinom_nnlf_int_f64( &
        3_c_int,idata(:3), &
        3_c_int,2.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('betanbinom_nnlf_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = betanbinom_nnlf(idata(:0), &
        3_c_int,2.0_dp,4.0_dp,0.0_dp)
    call scifort_betanbinom_nnlf_int_f64( &
        0_c_int,idata(:0), &
        3_c_int,2.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('betanbinom_nnlf_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = betanbinom_nnlf(idata(:3), &
        -1_c_int,2.0_dp,4.0_dp,0.0_dp)
    call scifort_betanbinom_nnlf_int_f64( &
        3_c_int,idata(:3), &
        -1_c_int,2.0_dp,4.0_dp,0.0_dp,value,status)
    call check_result('betanbinom_nnlf_int:invalid')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = yulesimon_loglikelihood(data(:3), &
        2.0_dp,0.0_dp)
    call scifort_yulesimon_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('yulesimon_loglikelihood:ordinary')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = yulesimon_loglikelihood(data(:0), &
        2.0_dp,0.0_dp)
    call scifort_yulesimon_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,value,status)
    call check_result('yulesimon_loglikelihood:empty')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = yulesimon_loglikelihood(data(:3), &
        -1.0_dp,0.0_dp)
    call scifort_yulesimon_loglikelihood_f64( &
        3_c_int,data(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('yulesimon_loglikelihood:invalid')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = yulesimon_loglikelihood(data(:3), &
        2.0_dp,0.0_dp)
    call scifort_yulesimon_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('yulesimon_loglikelihood:nan')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = yulesimon_loglikelihood(data(:3), &
        2.0_dp,0.0_dp)
    call scifort_yulesimon_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('yulesimon_loglikelihood:infinity')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = yulesimon_loglikelihood(data(:3), &
        2.0_dp,0.0_dp)
    call scifort_yulesimon_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('yulesimon_loglikelihood:fractional')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = yulesimon_nnlf(data(:3), &
        2.0_dp,0.0_dp)
    call scifort_yulesimon_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('yulesimon_nnlf:ordinary')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = yulesimon_nnlf(data(:0), &
        2.0_dp,0.0_dp)
    call scifort_yulesimon_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,value,status)
    call check_result('yulesimon_nnlf:empty')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = yulesimon_nnlf(data(:3), &
        -1.0_dp,0.0_dp)
    call scifort_yulesimon_nnlf_f64( &
        3_c_int,data(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('yulesimon_nnlf:invalid')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = yulesimon_nnlf(data(:3), &
        2.0_dp,0.0_dp)
    call scifort_yulesimon_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('yulesimon_nnlf:nan')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = yulesimon_nnlf(data(:3), &
        2.0_dp,0.0_dp)
    call scifort_yulesimon_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('yulesimon_nnlf:infinity')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = yulesimon_nnlf(data(:3), &
        2.0_dp,0.0_dp)
    call scifort_yulesimon_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('yulesimon_nnlf:fractional')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = yulesimon_loglikelihood(idata(:3), &
        2.0_dp,0.0_dp)
    call scifort_yulesimon_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('yulesimon_loglikelihood_int:ordinary')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = yulesimon_loglikelihood(idata(:0), &
        2.0_dp,0.0_dp)
    call scifort_yulesimon_loglikelihood_int_f64( &
        0_c_int,idata(:0), &
        2.0_dp,0.0_dp,value,status)
    call check_result('yulesimon_loglikelihood_int:empty')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = yulesimon_loglikelihood(idata(:3), &
        -1.0_dp,0.0_dp)
    call scifort_yulesimon_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('yulesimon_loglikelihood_int:invalid')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = yulesimon_nnlf(idata(:3), &
        2.0_dp,0.0_dp)
    call scifort_yulesimon_nnlf_int_f64( &
        3_c_int,idata(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('yulesimon_nnlf_int:ordinary')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = yulesimon_nnlf(idata(:0), &
        2.0_dp,0.0_dp)
    call scifort_yulesimon_nnlf_int_f64( &
        0_c_int,idata(:0), &
        2.0_dp,0.0_dp,value,status)
    call check_result('yulesimon_nnlf_int:empty')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = yulesimon_nnlf(idata(:3), &
        -1.0_dp,0.0_dp)
    call scifort_yulesimon_nnlf_int_f64( &
        3_c_int,idata(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('yulesimon_nnlf_int:invalid')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = zipf_loglikelihood(data(:3), &
        2.0_dp,0.0_dp)
    call scifort_zipf_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('zipf_loglikelihood:ordinary')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = zipf_loglikelihood(data(:0), &
        2.0_dp,0.0_dp)
    call scifort_zipf_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,value,status)
    call check_result('zipf_loglikelihood:empty')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = zipf_loglikelihood(data(:3), &
        -1.0_dp,0.0_dp)
    call scifort_zipf_loglikelihood_f64( &
        3_c_int,data(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('zipf_loglikelihood:invalid')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = zipf_loglikelihood(data(:3), &
        2.0_dp,0.0_dp)
    call scifort_zipf_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('zipf_loglikelihood:nan')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = zipf_loglikelihood(data(:3), &
        2.0_dp,0.0_dp)
    call scifort_zipf_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('zipf_loglikelihood:infinity')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = zipf_loglikelihood(data(:3), &
        2.0_dp,0.0_dp)
    call scifort_zipf_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('zipf_loglikelihood:fractional')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = zipf_nnlf(data(:3), &
        2.0_dp,0.0_dp)
    call scifort_zipf_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('zipf_nnlf:ordinary')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = zipf_nnlf(data(:0), &
        2.0_dp,0.0_dp)
    call scifort_zipf_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,0.0_dp,value,status)
    call check_result('zipf_nnlf:empty')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = zipf_nnlf(data(:3), &
        -1.0_dp,0.0_dp)
    call scifort_zipf_nnlf_f64( &
        3_c_int,data(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('zipf_nnlf:invalid')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = zipf_nnlf(data(:3), &
        2.0_dp,0.0_dp)
    call scifort_zipf_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('zipf_nnlf:nan')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = zipf_nnlf(data(:3), &
        2.0_dp,0.0_dp)
    call scifort_zipf_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('zipf_nnlf:infinity')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = zipf_nnlf(data(:3), &
        2.0_dp,0.0_dp)
    call scifort_zipf_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('zipf_nnlf:fractional')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = zipf_loglikelihood(idata(:3), &
        2.0_dp,0.0_dp)
    call scifort_zipf_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('zipf_loglikelihood_int:ordinary')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = zipf_loglikelihood(idata(:0), &
        2.0_dp,0.0_dp)
    call scifort_zipf_loglikelihood_int_f64( &
        0_c_int,idata(:0), &
        2.0_dp,0.0_dp,value,status)
    call check_result('zipf_loglikelihood_int:empty')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = zipf_loglikelihood(idata(:3), &
        -1.0_dp,0.0_dp)
    call scifort_zipf_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('zipf_loglikelihood_int:invalid')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = zipf_nnlf(idata(:3), &
        2.0_dp,0.0_dp)
    call scifort_zipf_nnlf_int_f64( &
        3_c_int,idata(:3), &
        2.0_dp,0.0_dp,value,status)
    call check_result('zipf_nnlf_int:ordinary')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = zipf_nnlf(idata(:0), &
        2.0_dp,0.0_dp)
    call scifort_zipf_nnlf_int_f64( &
        0_c_int,idata(:0), &
        2.0_dp,0.0_dp,value,status)
    call check_result('zipf_nnlf_int:empty')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = zipf_nnlf(idata(:3), &
        -1.0_dp,0.0_dp)
    call scifort_zipf_nnlf_int_f64( &
        3_c_int,idata(:3), &
        -1.0_dp,0.0_dp,value,status)
    call check_result('zipf_nnlf_int:invalid')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = zipfian_loglikelihood(data(:3), &
        2.0_dp,5.0_dp,0.0_dp)
    call scifort_zipfian_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,5.0_dp,0.0_dp,value,status)
    call check_result('zipfian_loglikelihood:ordinary')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = zipfian_loglikelihood(data(:0), &
        2.0_dp,5.0_dp,0.0_dp)
    call scifort_zipfian_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,5.0_dp,0.0_dp,value,status)
    call check_result('zipfian_loglikelihood:empty')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = zipfian_loglikelihood(data(:3), &
        -1.0_dp,5.0_dp,0.0_dp)
    call scifort_zipfian_loglikelihood_f64( &
        3_c_int,data(:3), &
        -1.0_dp,5.0_dp,0.0_dp,value,status)
    call check_result('zipfian_loglikelihood:invalid')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = zipfian_loglikelihood(data(:3), &
        2.0_dp,5.0_dp,0.0_dp)
    call scifort_zipfian_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,5.0_dp,0.0_dp,value,status)
    call check_result('zipfian_loglikelihood:nan')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = zipfian_loglikelihood(data(:3), &
        2.0_dp,5.0_dp,0.0_dp)
    call scifort_zipfian_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,5.0_dp,0.0_dp,value,status)
    call check_result('zipfian_loglikelihood:infinity')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = zipfian_loglikelihood(data(:3), &
        2.0_dp,5.0_dp,0.0_dp)
    call scifort_zipfian_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,5.0_dp,0.0_dp,value,status)
    call check_result('zipfian_loglikelihood:fractional')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = zipfian_nnlf(data(:3), &
        2.0_dp,5.0_dp,0.0_dp)
    call scifort_zipfian_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,5.0_dp,0.0_dp,value,status)
    call check_result('zipfian_nnlf:ordinary')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = zipfian_nnlf(data(:0), &
        2.0_dp,5.0_dp,0.0_dp)
    call scifort_zipfian_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,5.0_dp,0.0_dp,value,status)
    call check_result('zipfian_nnlf:empty')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = zipfian_nnlf(data(:3), &
        -1.0_dp,5.0_dp,0.0_dp)
    call scifort_zipfian_nnlf_f64( &
        3_c_int,data(:3), &
        -1.0_dp,5.0_dp,0.0_dp,value,status)
    call check_result('zipfian_nnlf:invalid')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = zipfian_nnlf(data(:3), &
        2.0_dp,5.0_dp,0.0_dp)
    call scifort_zipfian_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,5.0_dp,0.0_dp,value,status)
    call check_result('zipfian_nnlf:nan')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = zipfian_nnlf(data(:3), &
        2.0_dp,5.0_dp,0.0_dp)
    call scifort_zipfian_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,5.0_dp,0.0_dp,value,status)
    call check_result('zipfian_nnlf:infinity')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = zipfian_nnlf(data(:3), &
        2.0_dp,5.0_dp,0.0_dp)
    call scifort_zipfian_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,5.0_dp,0.0_dp,value,status)
    call check_result('zipfian_nnlf:fractional')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = zipfian_loglikelihood(idata(:3), &
        2.0_dp,5_c_int,0.0_dp)
    call scifort_zipfian_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        2.0_dp,5_c_int,0.0_dp,value,status)
    call check_result('zipfian_loglikelihood_int:ordinary')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = zipfian_loglikelihood(idata(:0), &
        2.0_dp,5_c_int,0.0_dp)
    call scifort_zipfian_loglikelihood_int_f64( &
        0_c_int,idata(:0), &
        2.0_dp,5_c_int,0.0_dp,value,status)
    call check_result('zipfian_loglikelihood_int:empty')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = zipfian_loglikelihood(idata(:3), &
        -1.0_dp,5_c_int,0.0_dp)
    call scifort_zipfian_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        -1.0_dp,5_c_int,0.0_dp,value,status)
    call check_result('zipfian_loglikelihood_int:invalid')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = zipfian_nnlf(idata(:3), &
        2.0_dp,5_c_int,0.0_dp)
    call scifort_zipfian_nnlf_int_f64( &
        3_c_int,idata(:3), &
        2.0_dp,5_c_int,0.0_dp,value,status)
    call check_result('zipfian_nnlf_int:ordinary')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = zipfian_nnlf(idata(:0), &
        2.0_dp,5_c_int,0.0_dp)
    call scifort_zipfian_nnlf_int_f64( &
        0_c_int,idata(:0), &
        2.0_dp,5_c_int,0.0_dp,value,status)
    call check_result('zipfian_nnlf_int:empty')
    data = [1.0_dp,2.0_dp,3.0_dp]
    idata = int(data,c_int)
    expected = zipfian_nnlf(idata(:3), &
        -1.0_dp,5_c_int,0.0_dp)
    call scifort_zipfian_nnlf_int_f64( &
        3_c_int,idata(:3), &
        -1.0_dp,5_c_int,0.0_dp,value,status)
    call check_result('zipfian_nnlf_int:invalid')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = skellam_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp)
    call scifort_skellam_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('skellam_loglikelihood:ordinary')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = skellam_loglikelihood(data(:0), &
        2.0_dp,3.0_dp,0.0_dp)
    call scifort_skellam_loglikelihood_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('skellam_loglikelihood:empty')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = skellam_loglikelihood(data(:3), &
        -1.0_dp,3.0_dp,0.0_dp)
    call scifort_skellam_loglikelihood_f64( &
        3_c_int,data(:3), &
        -1.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('skellam_loglikelihood:invalid')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = skellam_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp)
    call scifort_skellam_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('skellam_loglikelihood:nan')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = skellam_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp)
    call scifort_skellam_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('skellam_loglikelihood:infinity')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = skellam_loglikelihood(data(:3), &
        2.0_dp,3.0_dp,0.0_dp)
    call scifort_skellam_loglikelihood_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('skellam_loglikelihood:fractional')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = skellam_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp)
    call scifort_skellam_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('skellam_nnlf:ordinary')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = skellam_nnlf(data(:0), &
        2.0_dp,3.0_dp,0.0_dp)
    call scifort_skellam_nnlf_f64( &
        0_c_int,data(:0), &
        2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('skellam_nnlf:empty')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = skellam_nnlf(data(:3), &
        -1.0_dp,3.0_dp,0.0_dp)
    call scifort_skellam_nnlf_f64( &
        3_c_int,data(:3), &
        -1.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('skellam_nnlf:invalid')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = skellam_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp)
    call scifort_skellam_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('skellam_nnlf:nan')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = skellam_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp)
    call scifort_skellam_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('skellam_nnlf:infinity')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = skellam_nnlf(data(:3), &
        2.0_dp,3.0_dp,0.0_dp)
    call scifort_skellam_nnlf_f64( &
        3_c_int,data(:3), &
        2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('skellam_nnlf:fractional')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = skellam_loglikelihood(idata(:3), &
        2.0_dp,3.0_dp,0.0_dp)
    call scifort_skellam_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('skellam_loglikelihood_int:ordinary')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = skellam_loglikelihood(idata(:0), &
        2.0_dp,3.0_dp,0.0_dp)
    call scifort_skellam_loglikelihood_int_f64( &
        0_c_int,idata(:0), &
        2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('skellam_loglikelihood_int:empty')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = skellam_loglikelihood(idata(:3), &
        -1.0_dp,3.0_dp,0.0_dp)
    call scifort_skellam_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        -1.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('skellam_loglikelihood_int:invalid')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = skellam_nnlf(idata(:3), &
        2.0_dp,3.0_dp,0.0_dp)
    call scifort_skellam_nnlf_int_f64( &
        3_c_int,idata(:3), &
        2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('skellam_nnlf_int:ordinary')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = skellam_nnlf(idata(:0), &
        2.0_dp,3.0_dp,0.0_dp)
    call scifort_skellam_nnlf_int_f64( &
        0_c_int,idata(:0), &
        2.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('skellam_nnlf_int:empty')
    data = [-1.0_dp,0.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = skellam_nnlf(idata(:3), &
        -1.0_dp,3.0_dp,0.0_dp)
    call scifort_skellam_nnlf_int_f64( &
        3_c_int,idata(:3), &
        -1.0_dp,3.0_dp,0.0_dp,value,status)
    call check_result('skellam_nnlf_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nchypergeom_fisher_loglikelihood(data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp)
    call scifort_nchypergeom_fisher_loglikelihood_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_fisher_loglikelihood:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nchypergeom_fisher_loglikelihood(data(:0), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp)
    call scifort_nchypergeom_fisher_loglikelihood_f64( &
        0_c_int,data(:0), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_fisher_loglikelihood:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nchypergeom_fisher_loglikelihood(data(:3), &
        -1.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp)
    call scifort_nchypergeom_fisher_loglikelihood_f64( &
        3_c_int,data(:3), &
        -1.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_fisher_loglikelihood:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = nchypergeom_fisher_loglikelihood(data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp)
    call scifort_nchypergeom_fisher_loglikelihood_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_fisher_loglikelihood:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = nchypergeom_fisher_loglikelihood(data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp)
    call scifort_nchypergeom_fisher_loglikelihood_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_fisher_loglikelihood:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = nchypergeom_fisher_loglikelihood(data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp)
    call scifort_nchypergeom_fisher_loglikelihood_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_fisher_loglikelihood:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nchypergeom_fisher_nnlf(data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp)
    call scifort_nchypergeom_fisher_nnlf_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_fisher_nnlf:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nchypergeom_fisher_nnlf(data(:0), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp)
    call scifort_nchypergeom_fisher_nnlf_f64( &
        0_c_int,data(:0), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_fisher_nnlf:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nchypergeom_fisher_nnlf(data(:3), &
        -1.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp)
    call scifort_nchypergeom_fisher_nnlf_f64( &
        3_c_int,data(:3), &
        -1.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_fisher_nnlf:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = nchypergeom_fisher_nnlf(data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp)
    call scifort_nchypergeom_fisher_nnlf_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_fisher_nnlf:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = nchypergeom_fisher_nnlf(data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp)
    call scifort_nchypergeom_fisher_nnlf_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_fisher_nnlf:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = nchypergeom_fisher_nnlf(data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp)
    call scifort_nchypergeom_fisher_nnlf_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_fisher_nnlf:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nchypergeom_fisher_loglikelihood(idata(:3), &
        12_c_int,5_c_int,4_c_int,1.5_dp,0.0_dp)
    call scifort_nchypergeom_fisher_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        12_c_int,5_c_int,4_c_int,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_fisher_loglikelihood_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nchypergeom_fisher_loglikelihood(idata(:0), &
        12_c_int,5_c_int,4_c_int,1.5_dp,0.0_dp)
    call scifort_nchypergeom_fisher_loglikelihood_int_f64( &
        0_c_int,idata(:0), &
        12_c_int,5_c_int,4_c_int,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_fisher_loglikelihood_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nchypergeom_fisher_loglikelihood(idata(:3), &
        -1_c_int,5_c_int,4_c_int,1.5_dp,0.0_dp)
    call scifort_nchypergeom_fisher_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        -1_c_int,5_c_int,4_c_int,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_fisher_loglikelihood_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nchypergeom_fisher_nnlf(idata(:3), &
        12_c_int,5_c_int,4_c_int,1.5_dp,0.0_dp)
    call scifort_nchypergeom_fisher_nnlf_int_f64( &
        3_c_int,idata(:3), &
        12_c_int,5_c_int,4_c_int,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_fisher_nnlf_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nchypergeom_fisher_nnlf(idata(:0), &
        12_c_int,5_c_int,4_c_int,1.5_dp,0.0_dp)
    call scifort_nchypergeom_fisher_nnlf_int_f64( &
        0_c_int,idata(:0), &
        12_c_int,5_c_int,4_c_int,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_fisher_nnlf_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nchypergeom_fisher_nnlf(idata(:3), &
        -1_c_int,5_c_int,4_c_int,1.5_dp,0.0_dp)
    call scifort_nchypergeom_fisher_nnlf_int_f64( &
        3_c_int,idata(:3), &
        -1_c_int,5_c_int,4_c_int,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_fisher_nnlf_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nchypergeom_wallenius_loglikelihood(data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp)
    call scifort_nchypergeom_wallenius_loglikelihood_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_wallenius_loglikelihood:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nchypergeom_wallenius_loglikelihood(data(:0), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp)
    call scifort_nchypergeom_wallenius_loglikelihood_f64( &
        0_c_int,data(:0), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_wallenius_loglikelihood:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nchypergeom_wallenius_loglikelihood(data(:3), &
        -1.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp)
    call scifort_nchypergeom_wallenius_loglikelihood_f64( &
        3_c_int,data(:3), &
        -1.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_wallenius_loglikelihood:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = nchypergeom_wallenius_loglikelihood(data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp)
    call scifort_nchypergeom_wallenius_loglikelihood_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_wallenius_loglikelihood:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = nchypergeom_wallenius_loglikelihood(data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp)
    call scifort_nchypergeom_wallenius_loglikelihood_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_wallenius_loglikelihood:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = nchypergeom_wallenius_loglikelihood(data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp)
    call scifort_nchypergeom_wallenius_loglikelihood_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_wallenius_loglikelihood:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nchypergeom_wallenius_nnlf(data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp)
    call scifort_nchypergeom_wallenius_nnlf_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_wallenius_nnlf:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nchypergeom_wallenius_nnlf(data(:0), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp)
    call scifort_nchypergeom_wallenius_nnlf_f64( &
        0_c_int,data(:0), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_wallenius_nnlf:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nchypergeom_wallenius_nnlf(data(:3), &
        -1.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp)
    call scifort_nchypergeom_wallenius_nnlf_f64( &
        3_c_int,data(:3), &
        -1.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_wallenius_nnlf:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = nchypergeom_wallenius_nnlf(data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp)
    call scifort_nchypergeom_wallenius_nnlf_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_wallenius_nnlf:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = nchypergeom_wallenius_nnlf(data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp)
    call scifort_nchypergeom_wallenius_nnlf_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_wallenius_nnlf:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    data(1) = 0.25_dp
    expected = nchypergeom_wallenius_nnlf(data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp)
    call scifort_nchypergeom_wallenius_nnlf_f64( &
        3_c_int,data(:3), &
        12.0_dp,5.0_dp,4.0_dp,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_wallenius_nnlf:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nchypergeom_wallenius_loglikelihood(idata(:3), &
        12_c_int,5_c_int,4_c_int,1.5_dp,0.0_dp)
    call scifort_nchypergeom_wallenius_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        12_c_int,5_c_int,4_c_int,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_wallenius_loglikelihood_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nchypergeom_wallenius_loglikelihood(idata(:0), &
        12_c_int,5_c_int,4_c_int,1.5_dp,0.0_dp)
    call scifort_nchypergeom_wallenius_loglikelihood_int_f64( &
        0_c_int,idata(:0), &
        12_c_int,5_c_int,4_c_int,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_wallenius_loglikelihood_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nchypergeom_wallenius_loglikelihood(idata(:3), &
        -1_c_int,5_c_int,4_c_int,1.5_dp,0.0_dp)
    call scifort_nchypergeom_wallenius_loglikelihood_int_f64( &
        3_c_int,idata(:3), &
        -1_c_int,5_c_int,4_c_int,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_wallenius_loglikelihood_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nchypergeom_wallenius_nnlf(idata(:3), &
        12_c_int,5_c_int,4_c_int,1.5_dp,0.0_dp)
    call scifort_nchypergeom_wallenius_nnlf_int_f64( &
        3_c_int,idata(:3), &
        12_c_int,5_c_int,4_c_int,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_wallenius_nnlf_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nchypergeom_wallenius_nnlf(idata(:0), &
        12_c_int,5_c_int,4_c_int,1.5_dp,0.0_dp)
    call scifort_nchypergeom_wallenius_nnlf_int_f64( &
        0_c_int,idata(:0), &
        12_c_int,5_c_int,4_c_int,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_wallenius_nnlf_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    expected = nchypergeom_wallenius_nnlf(idata(:3), &
        -1_c_int,5_c_int,4_c_int,1.5_dp,0.0_dp)
    call scifort_nchypergeom_wallenius_nnlf_int_f64( &
        3_c_int,idata(:3), &
        -1_c_int,5_c_int,4_c_int,1.5_dp,0.0_dp,value,status)
    call check_result('nchypergeom_wallenius_nnlf_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [0.2_dp,0.4_dp,0.7_dp]
    expected = poisson_binom_loglikelihood(data(:3), &
        probs(:3),0.0_dp)
    call scifort_poisson_binom_loglikelihood_f64( &
        3_c_int,3_c_int,data(:3), &
        probs(:3),0.0_dp,value,status)
    call check_result('poisson_binom_loglikelihood:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [0.2_dp,0.4_dp,0.7_dp]
    expected = poisson_binom_loglikelihood(data(:0), &
        probs(:3),0.0_dp)
    call scifort_poisson_binom_loglikelihood_f64( &
        0_c_int,3_c_int,data(:0), &
        probs(:3),0.0_dp,value,status)
    call check_result('poisson_binom_loglikelihood:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [-1.0_dp,0.4_dp,0.7_dp]
    expected = poisson_binom_loglikelihood(data(:3), &
        probs(:3),0.0_dp)
    call scifort_poisson_binom_loglikelihood_f64( &
        3_c_int,3_c_int,data(:3), &
        probs(:3),0.0_dp,value,status)
    call check_result('poisson_binom_loglikelihood:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = poisson_binom_loglikelihood(data(:3), &
        probs(:3),0.0_dp)
    call scifort_poisson_binom_loglikelihood_f64( &
        3_c_int,3_c_int,data(:3), &
        probs(:3),0.0_dp,value,status)
    call check_result('poisson_binom_loglikelihood:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = poisson_binom_loglikelihood(data(:3), &
        probs(:3),0.0_dp)
    call scifort_poisson_binom_loglikelihood_f64( &
        3_c_int,3_c_int,data(:3), &
        probs(:3),0.0_dp,value,status)
    call check_result('poisson_binom_loglikelihood:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = 0.25_dp
    expected = poisson_binom_loglikelihood(data(:3), &
        probs(:3),0.0_dp)
    call scifort_poisson_binom_loglikelihood_f64( &
        3_c_int,3_c_int,data(:3), &
        probs(:3),0.0_dp,value,status)
    call check_result('poisson_binom_loglikelihood:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [0.2_dp,0.4_dp,0.7_dp]
    expected = poisson_binom_loglikelihood(data(:3), &
        probs(:0),0.0_dp)
    call scifort_poisson_binom_loglikelihood_f64( &
        3_c_int,0_c_int,data(:3), &
        probs(:0),0.0_dp,value,status)
    call check_result('poisson_binom_loglikelihood:empty_probabilities')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [0.2_dp,0.4_dp,0.7_dp]
    expected = poisson_binom_loglikelihood(data(:0), &
        probs(:0),0.0_dp)
    call scifort_poisson_binom_loglikelihood_f64( &
        0_c_int,0_c_int,data(:0), &
        probs(:0),0.0_dp,value,status)
    call check_result('poisson_binom_loglikelihood:both_empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [0.2_dp,0.4_dp,0.7_dp]
    expected = poisson_binom_nnlf(data(:3), &
        probs(:3),0.0_dp)
    call scifort_poisson_binom_nnlf_f64( &
        3_c_int,3_c_int,data(:3), &
        probs(:3),0.0_dp,value,status)
    call check_result('poisson_binom_nnlf:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [0.2_dp,0.4_dp,0.7_dp]
    expected = poisson_binom_nnlf(data(:0), &
        probs(:3),0.0_dp)
    call scifort_poisson_binom_nnlf_f64( &
        0_c_int,3_c_int,data(:0), &
        probs(:3),0.0_dp,value,status)
    call check_result('poisson_binom_nnlf:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [-1.0_dp,0.4_dp,0.7_dp]
    expected = poisson_binom_nnlf(data(:3), &
        probs(:3),0.0_dp)
    call scifort_poisson_binom_nnlf_f64( &
        3_c_int,3_c_int,data(:3), &
        probs(:3),0.0_dp,value,status)
    call check_result('poisson_binom_nnlf:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = poisson_binom_nnlf(data(:3), &
        probs(:3),0.0_dp)
    call scifort_poisson_binom_nnlf_f64( &
        3_c_int,3_c_int,data(:3), &
        probs(:3),0.0_dp,value,status)
    call check_result('poisson_binom_nnlf:nan')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = ieee_value(0.0_dp,ieee_positive_inf)
    expected = poisson_binom_nnlf(data(:3), &
        probs(:3),0.0_dp)
    call scifort_poisson_binom_nnlf_f64( &
        3_c_int,3_c_int,data(:3), &
        probs(:3),0.0_dp,value,status)
    call check_result('poisson_binom_nnlf:infinity')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [0.2_dp,0.4_dp,0.7_dp]
    data(1) = 0.25_dp
    expected = poisson_binom_nnlf(data(:3), &
        probs(:3),0.0_dp)
    call scifort_poisson_binom_nnlf_f64( &
        3_c_int,3_c_int,data(:3), &
        probs(:3),0.0_dp,value,status)
    call check_result('poisson_binom_nnlf:fractional')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [0.2_dp,0.4_dp,0.7_dp]
    expected = poisson_binom_nnlf(data(:3), &
        probs(:0),0.0_dp)
    call scifort_poisson_binom_nnlf_f64( &
        3_c_int,0_c_int,data(:3), &
        probs(:0),0.0_dp,value,status)
    call check_result('poisson_binom_nnlf:empty_probabilities')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [0.2_dp,0.4_dp,0.7_dp]
    expected = poisson_binom_nnlf(data(:0), &
        probs(:0),0.0_dp)
    call scifort_poisson_binom_nnlf_f64( &
        0_c_int,0_c_int,data(:0), &
        probs(:0),0.0_dp,value,status)
    call check_result('poisson_binom_nnlf:both_empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [0.2_dp,0.4_dp,0.7_dp]
    expected = poisson_binom_loglikelihood(idata(:3), &
        probs(:3),0.0_dp)
    call scifort_poisson_binom_loglikelihood_int_f64( &
        3_c_int,3_c_int,idata(:3), &
        probs(:3),0.0_dp,value,status)
    call check_result('poisson_binom_loglikelihood_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [0.2_dp,0.4_dp,0.7_dp]
    expected = poisson_binom_loglikelihood(idata(:0), &
        probs(:3),0.0_dp)
    call scifort_poisson_binom_loglikelihood_int_f64( &
        0_c_int,3_c_int,idata(:0), &
        probs(:3),0.0_dp,value,status)
    call check_result('poisson_binom_loglikelihood_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [-1.0_dp,0.4_dp,0.7_dp]
    expected = poisson_binom_loglikelihood(idata(:3), &
        probs(:3),0.0_dp)
    call scifort_poisson_binom_loglikelihood_int_f64( &
        3_c_int,3_c_int,idata(:3), &
        probs(:3),0.0_dp,value,status)
    call check_result('poisson_binom_loglikelihood_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [0.2_dp,0.4_dp,0.7_dp]
    expected = poisson_binom_loglikelihood(idata(:3), &
        probs(:0),0.0_dp)
    call scifort_poisson_binom_loglikelihood_int_f64( &
        3_c_int,0_c_int,idata(:3), &
        probs(:0),0.0_dp,value,status)
    call check_result('poisson_binom_loglikelihood_int:empty_probabilities')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [0.2_dp,0.4_dp,0.7_dp]
    expected = poisson_binom_loglikelihood(idata(:0), &
        probs(:0),0.0_dp)
    call scifort_poisson_binom_loglikelihood_int_f64( &
        0_c_int,0_c_int,idata(:0), &
        probs(:0),0.0_dp,value,status)
    call check_result('poisson_binom_loglikelihood_int:both_empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [0.2_dp,0.4_dp,0.7_dp]
    expected = poisson_binom_nnlf(idata(:3), &
        probs(:3),0.0_dp)
    call scifort_poisson_binom_nnlf_int_f64( &
        3_c_int,3_c_int,idata(:3), &
        probs(:3),0.0_dp,value,status)
    call check_result('poisson_binom_nnlf_int:ordinary')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [0.2_dp,0.4_dp,0.7_dp]
    expected = poisson_binom_nnlf(idata(:0), &
        probs(:3),0.0_dp)
    call scifort_poisson_binom_nnlf_int_f64( &
        0_c_int,3_c_int,idata(:0), &
        probs(:3),0.0_dp,value,status)
    call check_result('poisson_binom_nnlf_int:empty')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [-1.0_dp,0.4_dp,0.7_dp]
    expected = poisson_binom_nnlf(idata(:3), &
        probs(:3),0.0_dp)
    call scifort_poisson_binom_nnlf_int_f64( &
        3_c_int,3_c_int,idata(:3), &
        probs(:3),0.0_dp,value,status)
    call check_result('poisson_binom_nnlf_int:invalid')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [0.2_dp,0.4_dp,0.7_dp]
    expected = poisson_binom_nnlf(idata(:3), &
        probs(:0),0.0_dp)
    call scifort_poisson_binom_nnlf_int_f64( &
        3_c_int,0_c_int,idata(:3), &
        probs(:0),0.0_dp,value,status)
    call check_result('poisson_binom_nnlf_int:empty_probabilities')
    data = [0.0_dp,1.0_dp,2.0_dp]
    idata = int(data,c_int)
    probs = [0.2_dp,0.4_dp,0.7_dp]
    expected = poisson_binom_nnlf(idata(:0), &
        probs(:0),0.0_dp)
    call scifort_poisson_binom_nnlf_int_f64( &
        0_c_int,0_c_int,idata(:0), &
        probs(:0),0.0_dp,value,status)
    call check_result('poisson_binom_nnlf_int:both_empty')
contains
    subroutine check_result(label)
        character(len=*), intent(in) :: label !! family, type and scenario under test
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
end program test_likelihood_discrete_c_api
