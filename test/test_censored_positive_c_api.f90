! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
program test_censored_positive_c_api
    use, intrinsic :: iso_c_binding, only : c_double, c_int
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_censored, only : censored_data, make_censored_data, &
        erlang_censored_loglikelihood, erlang_censored_nnlf, &
        invgamma_censored_loglikelihood, invgamma_censored_nnlf, &
        invgauss_censored_loglikelihood, invgauss_censored_nnlf, &
        recipinvgauss_censored_loglikelihood, recipinvgauss_censored_nnlf, &
        dgamma_censored_loglikelihood, dgamma_censored_nnlf, &
        dweibull_censored_loglikelihood, dweibull_censored_nnlf, &
        loggamma_censored_loglikelihood, loggamma_censored_nnlf, &
        gennorm_censored_loglikelihood, gennorm_censored_nnlf, &
        halfgennorm_censored_loglikelihood, halfgennorm_censored_nnlf, &
        laplace_asymmetric_censored_loglikelihood, laplace_asymmetric_censored_nnlf, &
        genlogistic_censored_loglikelihood, genlogistic_censored_nnlf, &
        gompertz_censored_loglikelihood, gompertz_censored_nnlf, &
        invweibull_censored_loglikelihood, invweibull_censored_nnlf, &
        weibull_max_censored_loglikelihood, weibull_max_censored_nnlf, &
        fatiguelife_censored_loglikelihood, fatiguelife_censored_nnlf, &
        powerlaw_censored_loglikelihood, powerlaw_censored_nnlf, &
        fisk_censored_loglikelihood, fisk_censored_nnlf, &
        lomax_censored_loglikelihood, lomax_censored_nnlf, &
        pareto_censored_loglikelihood, pareto_censored_nnlf, &
        loglaplace_censored_loglikelihood, loglaplace_censored_nnlf, &
        kappa3_censored_loglikelihood, kappa3_censored_nnlf, &
        exponpow_censored_loglikelihood, exponpow_censored_nnlf, &
        powernorm_censored_loglikelihood, powernorm_censored_nnlf, &
        genhalflogistic_censored_loglikelihood, genhalflogistic_censored_nnlf, &
        truncexpon_censored_loglikelihood, truncexpon_censored_nnlf, &
        bradford_censored_loglikelihood, bradford_censored_nnlf
    use scifort_c_api_generated_censored
    implicit none
    real(c_double) :: exact(3), left(1), right(1), lower(2), upper(2), intervals(2,2)
    real(c_double) :: value, expected
    integer(c_int) :: status
    type(censored_data) :: data

    exact = [0.15_dp,0.3_dp,0.55_dp]
    left = [0.1_dp]
    right = [0.65_dp]
    lower = [0.2_dp,0.4_dp]
    upper = [0.25_dp,0.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = erlang_censored_loglikelihood(data,2.0_dp,0.0_dp,1.0_dp)
    call scifort_erlang_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,2.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'erlang finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'erlang loglikelihood native/C mismatch'
    expected = erlang_censored_nnlf(data,2.0_dp,0.0_dp,1.0_dp)
    call scifort_erlang_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,2.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'erlang finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'erlang nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]
    left = [0.1_dp]
    right = [0.65_dp]
    lower = [0.2_dp,0.4_dp]
    upper = [0.25_dp,0.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = invgamma_censored_loglikelihood(data,2.0_dp,0.0_dp,1.0_dp)
    call scifort_invgamma_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,2.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'invgamma finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'invgamma loglikelihood native/C mismatch'
    expected = invgamma_censored_nnlf(data,2.0_dp,0.0_dp,1.0_dp)
    call scifort_invgamma_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,2.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'invgamma finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'invgamma nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]
    left = [0.1_dp]
    right = [0.65_dp]
    lower = [0.2_dp,0.4_dp]
    upper = [0.25_dp,0.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = invgauss_censored_loglikelihood(data,1.5_dp,0.0_dp,1.0_dp)
    call scifort_invgauss_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'invgauss finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'invgauss loglikelihood native/C mismatch'
    expected = invgauss_censored_nnlf(data,1.5_dp,0.0_dp,1.0_dp)
    call scifort_invgauss_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'invgauss finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'invgauss nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]
    left = [0.1_dp]
    right = [0.65_dp]
    lower = [0.2_dp,0.4_dp]
    upper = [0.25_dp,0.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = recipinvgauss_censored_loglikelihood(data,1.5_dp,0.0_dp,1.0_dp)
    call scifort_recipinvgauss_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'recipinvgauss finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'recipinvgauss loglikelihood native/C mismatch'
    expected = recipinvgauss_censored_nnlf(data,1.5_dp,0.0_dp,1.0_dp)
    call scifort_recipinvgauss_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'recipinvgauss finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'recipinvgauss nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]
    left = [0.1_dp]
    right = [0.65_dp]
    lower = [0.2_dp,0.4_dp]
    upper = [0.25_dp,0.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = dgamma_censored_loglikelihood(data,2.0_dp,0.0_dp,1.0_dp)
    call scifort_dgamma_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,2.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'dgamma finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'dgamma loglikelihood native/C mismatch'
    expected = dgamma_censored_nnlf(data,2.0_dp,0.0_dp,1.0_dp)
    call scifort_dgamma_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,2.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'dgamma finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'dgamma nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]
    left = [0.1_dp]
    right = [0.65_dp]
    lower = [0.2_dp,0.4_dp]
    upper = [0.25_dp,0.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = dweibull_censored_loglikelihood(data,1.7_dp,0.0_dp,1.0_dp)
    call scifort_dweibull_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.7_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'dweibull finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'dweibull loglikelihood native/C mismatch'
    expected = dweibull_censored_nnlf(data,1.7_dp,0.0_dp,1.0_dp)
    call scifort_dweibull_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.7_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'dweibull finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'dweibull nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]
    left = [0.1_dp]
    right = [0.65_dp]
    lower = [0.2_dp,0.4_dp]
    upper = [0.25_dp,0.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = loggamma_censored_loglikelihood(data,2.0_dp,0.0_dp,1.0_dp)
    call scifort_loggamma_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,2.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'loggamma finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'loggamma loglikelihood native/C mismatch'
    expected = loggamma_censored_nnlf(data,2.0_dp,0.0_dp,1.0_dp)
    call scifort_loggamma_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,2.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'loggamma finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'loggamma nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]
    left = [0.1_dp]
    right = [0.65_dp]
    lower = [0.2_dp,0.4_dp]
    upper = [0.25_dp,0.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = gennorm_censored_loglikelihood(data,1.5_dp,0.0_dp,1.0_dp)
    call scifort_gennorm_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'gennorm finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'gennorm loglikelihood native/C mismatch'
    expected = gennorm_censored_nnlf(data,1.5_dp,0.0_dp,1.0_dp)
    call scifort_gennorm_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'gennorm finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'gennorm nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]
    left = [0.1_dp]
    right = [0.65_dp]
    lower = [0.2_dp,0.4_dp]
    upper = [0.25_dp,0.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = halfgennorm_censored_loglikelihood(data,1.5_dp,0.0_dp,1.0_dp)
    call scifort_halfgennorm_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'halfgennorm finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'halfgennorm loglikelihood native/C mismatch'
    expected = halfgennorm_censored_nnlf(data,1.5_dp,0.0_dp,1.0_dp)
    call scifort_halfgennorm_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'halfgennorm finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'halfgennorm nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]
    left = [0.1_dp]
    right = [0.65_dp]
    lower = [0.2_dp,0.4_dp]
    upper = [0.25_dp,0.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = laplace_asymmetric_censored_loglikelihood(data,1.3_dp,0.0_dp,1.0_dp)
    call scifort_laplace_asymmetric_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.3_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'laplace_asymmetric finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'laplace_asymmetric loglikelihood native/C mismatch'
    expected = laplace_asymmetric_censored_nnlf(data,1.3_dp,0.0_dp,1.0_dp)
    call scifort_laplace_asymmetric_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.3_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'laplace_asymmetric finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'laplace_asymmetric nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]
    left = [0.1_dp]
    right = [0.65_dp]
    lower = [0.2_dp,0.4_dp]
    upper = [0.25_dp,0.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = genlogistic_censored_loglikelihood(data,1.4_dp,0.0_dp,1.0_dp)
    call scifort_genlogistic_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.4_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'genlogistic finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'genlogistic loglikelihood native/C mismatch'
    expected = genlogistic_censored_nnlf(data,1.4_dp,0.0_dp,1.0_dp)
    call scifort_genlogistic_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.4_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'genlogistic finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'genlogistic nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]
    left = [0.1_dp]
    right = [0.65_dp]
    lower = [0.2_dp,0.4_dp]
    upper = [0.25_dp,0.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = gompertz_censored_loglikelihood(data,1.2_dp,0.0_dp,1.0_dp)
    call scifort_gompertz_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'gompertz finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'gompertz loglikelihood native/C mismatch'
    expected = gompertz_censored_nnlf(data,1.2_dp,0.0_dp,1.0_dp)
    call scifort_gompertz_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'gompertz finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'gompertz nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]
    left = [0.1_dp]
    right = [0.65_dp]
    lower = [0.2_dp,0.4_dp]
    upper = [0.25_dp,0.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = invweibull_censored_loglikelihood(data,1.8_dp,0.0_dp,1.0_dp)
    call scifort_invweibull_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.8_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'invweibull finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'invweibull loglikelihood native/C mismatch'
    expected = invweibull_censored_nnlf(data,1.8_dp,0.0_dp,1.0_dp)
    call scifort_invweibull_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.8_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'invweibull finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'invweibull nnlf native/C mismatch'
    exact = [-0.15_dp,-0.3_dp,-0.55_dp]
    left = [-0.65_dp]
    right = [-0.1_dp]
    lower = [-0.25_dp,-0.5_dp]
    upper = [-0.2_dp,-0.4_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = weibull_max_censored_loglikelihood(data,1.7_dp,0.0_dp,1.0_dp)
    call scifort_weibull_max_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.7_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'weibull_max finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'weibull_max loglikelihood native/C mismatch'
    expected = weibull_max_censored_nnlf(data,1.7_dp,0.0_dp,1.0_dp)
    call scifort_weibull_max_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.7_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'weibull_max finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'weibull_max nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]
    left = [0.1_dp]
    right = [0.65_dp]
    lower = [0.2_dp,0.4_dp]
    upper = [0.25_dp,0.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = fatiguelife_censored_loglikelihood(data,0.8_dp,0.0_dp,1.0_dp)
    call scifort_fatiguelife_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.8_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'fatiguelife finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'fatiguelife loglikelihood native/C mismatch'
    expected = fatiguelife_censored_nnlf(data,0.8_dp,0.0_dp,1.0_dp)
    call scifort_fatiguelife_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.8_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'fatiguelife finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'fatiguelife nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]
    left = [0.1_dp]
    right = [0.65_dp]
    lower = [0.2_dp,0.4_dp]
    upper = [0.25_dp,0.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = powerlaw_censored_loglikelihood(data,1.7_dp,0.0_dp,1.0_dp)
    call scifort_powerlaw_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.7_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'powerlaw finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'powerlaw loglikelihood native/C mismatch'
    expected = powerlaw_censored_nnlf(data,1.7_dp,0.0_dp,1.0_dp)
    call scifort_powerlaw_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.7_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'powerlaw finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'powerlaw nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]
    left = [0.1_dp]
    right = [0.65_dp]
    lower = [0.2_dp,0.4_dp]
    upper = [0.25_dp,0.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = fisk_censored_loglikelihood(data,1.8_dp,0.0_dp,1.0_dp)
    call scifort_fisk_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.8_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'fisk finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'fisk loglikelihood native/C mismatch'
    expected = fisk_censored_nnlf(data,1.8_dp,0.0_dp,1.0_dp)
    call scifort_fisk_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.8_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'fisk finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'fisk nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]
    left = [0.1_dp]
    right = [0.65_dp]
    lower = [0.2_dp,0.4_dp]
    upper = [0.25_dp,0.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = lomax_censored_loglikelihood(data,1.2_dp,0.0_dp,1.0_dp)
    call scifort_lomax_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'lomax finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'lomax loglikelihood native/C mismatch'
    expected = lomax_censored_nnlf(data,1.2_dp,0.0_dp,1.0_dp)
    call scifort_lomax_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'lomax finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'lomax nnlf native/C mismatch'
    exact = [1.15_dp,1.3_dp,1.55_dp]
    left = [1.1_dp]
    right = [1.65_dp]
    lower = [1.2_dp,1.4_dp]
    upper = [1.25_dp,1.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = pareto_censored_loglikelihood(data,2.1_dp,0.0_dp,1.0_dp)
    call scifort_pareto_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,2.1_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'pareto finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'pareto loglikelihood native/C mismatch'
    expected = pareto_censored_nnlf(data,2.1_dp,0.0_dp,1.0_dp)
    call scifort_pareto_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,2.1_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'pareto finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'pareto nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]
    left = [0.1_dp]
    right = [0.65_dp]
    lower = [0.2_dp,0.4_dp]
    upper = [0.25_dp,0.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = loglaplace_censored_loglikelihood(data,1.4_dp,0.0_dp,1.0_dp)
    call scifort_loglaplace_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.4_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'loglaplace finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'loglaplace loglikelihood native/C mismatch'
    expected = loglaplace_censored_nnlf(data,1.4_dp,0.0_dp,1.0_dp)
    call scifort_loglaplace_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.4_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'loglaplace finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'loglaplace nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]
    left = [0.1_dp]
    right = [0.65_dp]
    lower = [0.2_dp,0.4_dp]
    upper = [0.25_dp,0.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = kappa3_censored_loglikelihood(data,1.5_dp,0.0_dp,1.0_dp)
    call scifort_kappa3_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'kappa3 finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'kappa3 loglikelihood native/C mismatch'
    expected = kappa3_censored_nnlf(data,1.5_dp,0.0_dp,1.0_dp)
    call scifort_kappa3_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'kappa3 finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'kappa3 nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]
    left = [0.1_dp]
    right = [0.65_dp]
    lower = [0.2_dp,0.4_dp]
    upper = [0.25_dp,0.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = exponpow_censored_loglikelihood(data,1.6_dp,0.0_dp,1.0_dp)
    call scifort_exponpow_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.6_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'exponpow finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'exponpow loglikelihood native/C mismatch'
    expected = exponpow_censored_nnlf(data,1.6_dp,0.0_dp,1.0_dp)
    call scifort_exponpow_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.6_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'exponpow finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'exponpow nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]
    left = [0.1_dp]
    right = [0.65_dp]
    lower = [0.2_dp,0.4_dp]
    upper = [0.25_dp,0.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = powernorm_censored_loglikelihood(data,1.4_dp,0.0_dp,1.0_dp)
    call scifort_powernorm_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.4_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'powernorm finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'powernorm loglikelihood native/C mismatch'
    expected = powernorm_censored_nnlf(data,1.4_dp,0.0_dp,1.0_dp)
    call scifort_powernorm_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.4_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'powernorm finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'powernorm nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]
    left = [0.1_dp]
    right = [0.65_dp]
    lower = [0.2_dp,0.4_dp]
    upper = [0.25_dp,0.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = genhalflogistic_censored_loglikelihood(data,0.7_dp,0.0_dp,1.0_dp)
    call scifort_genhalflogistic_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.7_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'genhalflogistic finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'genhalflogistic loglikelihood native/C mismatch'
    expected = genhalflogistic_censored_nnlf(data,0.7_dp,0.0_dp,1.0_dp)
    call scifort_genhalflogistic_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.7_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'genhalflogistic finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'genhalflogistic nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]
    left = [0.1_dp]
    right = [0.65_dp]
    lower = [0.2_dp,0.4_dp]
    upper = [0.25_dp,0.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = truncexpon_censored_loglikelihood(data,1.3_dp,0.0_dp,1.0_dp)
    call scifort_truncexpon_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.3_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'truncexpon finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'truncexpon loglikelihood native/C mismatch'
    expected = truncexpon_censored_nnlf(data,1.3_dp,0.0_dp,1.0_dp)
    call scifort_truncexpon_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.3_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'truncexpon finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'truncexpon nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]
    left = [0.1_dp]
    right = [0.65_dp]
    lower = [0.2_dp,0.4_dp]
    upper = [0.25_dp,0.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = bradford_censored_loglikelihood(data,1.2_dp,0.0_dp,1.0_dp)
    call scifort_bradford_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'bradford finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'bradford loglikelihood native/C mismatch'
    expected = bradford_censored_nnlf(data,1.2_dp,0.0_dp,1.0_dp)
    call scifort_bradford_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'bradford finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'bradford nnlf native/C mismatch'
    print '(a)', 'Censored native/C comparison passed for the 26 positive-shape families.'
end program test_censored_positive_c_api
