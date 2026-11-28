! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
program test_censored_batch_c_api
    use, intrinsic :: iso_c_binding, only : c_double, c_int
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_censored, only : censored_data, make_censored_data, &
        halfnorm_censored_loglikelihood, halfnorm_censored_nnlf, &
        halfcauchy_censored_loglikelihood, halfcauchy_censored_nnlf, &
        halflogistic_censored_loglikelihood, halflogistic_censored_nnlf, &
        gumbel_r_censored_loglikelihood, gumbel_r_censored_nnlf, &
        gumbel_l_censored_loglikelihood, gumbel_l_censored_nnlf, &
        levy_censored_loglikelihood, levy_censored_nnlf, &
        levy_l_censored_loglikelihood, levy_l_censored_nnlf, &
        landau_censored_loglikelihood, landau_censored_nnlf, &
        uniform_censored_loglikelihood, uniform_censored_nnlf, &
        arcsine_censored_loglikelihood, arcsine_censored_nnlf, &
        cosine_censored_loglikelihood, cosine_censored_nnlf, &
        anglit_censored_loglikelihood, anglit_censored_nnlf, &
        semicircular_censored_loglikelihood, semicircular_censored_nnlf, &
        maxwell_censored_loglikelihood, maxwell_censored_nnlf, &
        moyal_censored_loglikelihood, moyal_censored_nnlf, &
        hypsecant_censored_loglikelihood, hypsecant_censored_nnlf, &
        gibrat_censored_loglikelihood, gibrat_censored_nnlf, &
        wald_censored_loglikelihood, wald_censored_nnlf, &
        kstwobign_censored_loglikelihood, kstwobign_censored_nnlf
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
    expected = halfnorm_censored_loglikelihood(data,0.0_dp,1.0_dp)
    call scifort_halfnorm_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'halfnorm finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'halfnorm loglikelihood native/C mismatch'
    expected = halfnorm_censored_nnlf(data,0.0_dp,1.0_dp)
    call scifort_halfnorm_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'halfnorm finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'halfnorm nnlf native/C mismatch'
    expected = halfcauchy_censored_loglikelihood(data,0.0_dp,1.0_dp)
    call scifort_halfcauchy_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'halfcauchy finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'halfcauchy loglikelihood native/C mismatch'
    expected = halfcauchy_censored_nnlf(data,0.0_dp,1.0_dp)
    call scifort_halfcauchy_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'halfcauchy finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'halfcauchy nnlf native/C mismatch'
    expected = halflogistic_censored_loglikelihood(data,0.0_dp,1.0_dp)
    call scifort_halflogistic_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'halflogistic finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'halflogistic loglikelihood native/C mismatch'
    expected = halflogistic_censored_nnlf(data,0.0_dp,1.0_dp)
    call scifort_halflogistic_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'halflogistic finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'halflogistic nnlf native/C mismatch'
    expected = gumbel_r_censored_loglikelihood(data,0.0_dp,1.0_dp)
    call scifort_gumbel_r_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'gumbel_r finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'gumbel_r loglikelihood native/C mismatch'
    expected = gumbel_r_censored_nnlf(data,0.0_dp,1.0_dp)
    call scifort_gumbel_r_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'gumbel_r finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'gumbel_r nnlf native/C mismatch'
    expected = gumbel_l_censored_loglikelihood(data,0.0_dp,1.0_dp)
    call scifort_gumbel_l_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'gumbel_l finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'gumbel_l loglikelihood native/C mismatch'
    expected = gumbel_l_censored_nnlf(data,0.0_dp,1.0_dp)
    call scifort_gumbel_l_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'gumbel_l finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'gumbel_l nnlf native/C mismatch'
    expected = levy_censored_loglikelihood(data,0.0_dp,1.0_dp)
    call scifort_levy_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'levy finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'levy loglikelihood native/C mismatch'
    expected = levy_censored_nnlf(data,0.0_dp,1.0_dp)
    call scifort_levy_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'levy finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'levy nnlf native/C mismatch'
    expected = levy_l_censored_loglikelihood(data,1.0_dp,1.0_dp)
    call scifort_levy_l_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'levy_l finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'levy_l loglikelihood native/C mismatch'
    expected = levy_l_censored_nnlf(data,1.0_dp,1.0_dp)
    call scifort_levy_l_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'levy_l finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'levy_l nnlf native/C mismatch'
    expected = landau_censored_loglikelihood(data,0.0_dp,1.0_dp)
    call scifort_landau_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'landau finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'landau loglikelihood native/C mismatch'
    expected = landau_censored_nnlf(data,0.0_dp,1.0_dp)
    call scifort_landau_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'landau finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'landau nnlf native/C mismatch'
    expected = uniform_censored_loglikelihood(data,0.0_dp,1.0_dp)
    call scifort_uniform_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'uniform finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'uniform loglikelihood native/C mismatch'
    expected = uniform_censored_nnlf(data,0.0_dp,1.0_dp)
    call scifort_uniform_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'uniform finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'uniform nnlf native/C mismatch'
    expected = arcsine_censored_loglikelihood(data,0.0_dp,1.0_dp)
    call scifort_arcsine_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'arcsine finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'arcsine loglikelihood native/C mismatch'
    expected = arcsine_censored_nnlf(data,0.0_dp,1.0_dp)
    call scifort_arcsine_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'arcsine finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'arcsine nnlf native/C mismatch'
    expected = cosine_censored_loglikelihood(data,0.0_dp,1.0_dp)
    call scifort_cosine_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'cosine finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'cosine loglikelihood native/C mismatch'
    expected = cosine_censored_nnlf(data,0.0_dp,1.0_dp)
    call scifort_cosine_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'cosine finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'cosine nnlf native/C mismatch'
    expected = anglit_censored_loglikelihood(data,0.0_dp,1.0_dp)
    call scifort_anglit_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'anglit finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'anglit loglikelihood native/C mismatch'
    expected = anglit_censored_nnlf(data,0.0_dp,1.0_dp)
    call scifort_anglit_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'anglit finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'anglit nnlf native/C mismatch'
    expected = semicircular_censored_loglikelihood(data,0.0_dp,1.0_dp)
    call scifort_semicircular_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'semicircular finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'semicircular loglikelihood native/C mismatch'
    expected = semicircular_censored_nnlf(data,0.0_dp,1.0_dp)
    call scifort_semicircular_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'semicircular finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'semicircular nnlf native/C mismatch'
    expected = maxwell_censored_loglikelihood(data,0.0_dp,1.0_dp)
    call scifort_maxwell_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'maxwell finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'maxwell loglikelihood native/C mismatch'
    expected = maxwell_censored_nnlf(data,0.0_dp,1.0_dp)
    call scifort_maxwell_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'maxwell finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'maxwell nnlf native/C mismatch'
    expected = moyal_censored_loglikelihood(data,0.0_dp,1.0_dp)
    call scifort_moyal_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'moyal finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'moyal loglikelihood native/C mismatch'
    expected = moyal_censored_nnlf(data,0.0_dp,1.0_dp)
    call scifort_moyal_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'moyal finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'moyal nnlf native/C mismatch'
    expected = hypsecant_censored_loglikelihood(data,0.0_dp,1.0_dp)
    call scifort_hypsecant_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'hypsecant finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'hypsecant loglikelihood native/C mismatch'
    expected = hypsecant_censored_nnlf(data,0.0_dp,1.0_dp)
    call scifort_hypsecant_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'hypsecant finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'hypsecant nnlf native/C mismatch'
    expected = gibrat_censored_loglikelihood(data,0.0_dp,1.0_dp)
    call scifort_gibrat_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'gibrat finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'gibrat loglikelihood native/C mismatch'
    expected = gibrat_censored_nnlf(data,0.0_dp,1.0_dp)
    call scifort_gibrat_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'gibrat finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'gibrat nnlf native/C mismatch'
    expected = wald_censored_loglikelihood(data,0.0_dp,1.0_dp)
    call scifort_wald_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'wald finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'wald loglikelihood native/C mismatch'
    expected = wald_censored_nnlf(data,0.0_dp,1.0_dp)
    call scifort_wald_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'wald finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'wald nnlf native/C mismatch'
    expected = kstwobign_censored_loglikelihood(data,0.0_dp,1.0_dp)
    call scifort_kstwobign_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'kstwobign finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'kstwobign loglikelihood native/C mismatch'
    expected = kstwobign_censored_nnlf(data,0.0_dp,1.0_dp)
    call scifort_kstwobign_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'kstwobign finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'kstwobign nnlf native/C mismatch'
    print '(a)', 'Censored native/C comparison passed for the 19-family batch.'
end program test_censored_batch_c_api
