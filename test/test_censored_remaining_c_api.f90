! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
program test_censored_remaining_c_api
    use, intrinsic :: iso_c_binding, only : c_double, c_int
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_censored, only : censored_data, make_censored_data, &
        levy_stable_censored_loglikelihood, levy_stable_censored_nnlf, &
        studentized_range_censored_loglikelihood, studentized_range_censored_nnlf, &
        nct_censored_loglikelihood, nct_censored_nnlf, &
        geninvgauss_censored_loglikelihood, geninvgauss_censored_nnlf, &
        norminvgauss_censored_loglikelihood, norminvgauss_censored_nnlf, &
        genhyperbolic_censored_loglikelihood, genhyperbolic_censored_nnlf, &
        ncx2_censored_loglikelihood, ncx2_censored_nnlf, &
        ncf_censored_loglikelihood, ncf_censored_nnlf, &
        dpareto_lognorm_censored_loglikelihood, dpareto_lognorm_censored_nnlf, &
        gausshyper_censored_loglikelihood, gausshyper_censored_nnlf, &
        kappa4_censored_loglikelihood, kappa4_censored_nnlf, &
        crystalball_censored_loglikelihood, crystalball_censored_nnlf, &
        gengamma_censored_loglikelihood, gengamma_censored_nnlf, &
        truncnorm_censored_loglikelihood, truncnorm_censored_nnlf, &
        truncweibull_min_censored_loglikelihood, truncweibull_min_censored_nnlf, &
        f_censored_loglikelihood, f_censored_nnlf, &
        jf_skew_t_censored_loglikelihood, jf_skew_t_censored_nnlf, &
        loguniform_censored_loglikelihood, loguniform_censored_nnlf, &
        truncpareto_censored_loglikelihood, truncpareto_censored_nnlf, &
        johnsonsb_censored_loglikelihood, johnsonsb_censored_nnlf, &
        johnsonsu_censored_loglikelihood, johnsonsu_censored_nnlf, &
        genexpon_censored_loglikelihood, genexpon_censored_nnlf, &
        exponweib_censored_loglikelihood, exponweib_censored_nnlf, &
        mielke_censored_loglikelihood, mielke_censored_nnlf, &
        powerlognorm_censored_loglikelihood, powerlognorm_censored_nnlf, &
        betaprime_censored_loglikelihood, betaprime_censored_nnlf, &
        trapezoid_censored_loglikelihood, trapezoid_censored_nnlf, &
        burr_censored_loglikelihood, burr_censored_nnlf, &
        burr12_censored_loglikelihood, burr12_censored_nnlf
    use scifort_c_api_generated_censored
    implicit none
    real(c_double) :: exact(3), left(1), right(1), lower(2), upper(2), intervals(2,2)
    real(c_double) :: value, expected
    integer(c_int) :: status
    type(censored_data) :: data

    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = levy_stable_censored_loglikelihood(data,1.5_dp,0.2_dp,0.0_dp,1.0_dp)
    call scifort_levy_stable_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,0.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'levy_stable finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'levy_stable loglikelihood native/C mismatch'
    expected = levy_stable_censored_nnlf(data,1.5_dp,0.2_dp,0.0_dp,1.0_dp)
    call scifort_levy_stable_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,0.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'levy_stable finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'levy_stable nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = studentized_range_censored_loglikelihood(data,3.0_dp,20.0_dp,0.0_dp,1.0_dp)
    call scifort_studentized_range_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,3.0_dp,20.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'studentized_range finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'studentized_range loglikelihood native/C mismatch'
    expected = studentized_range_censored_nnlf(data,3.0_dp,20.0_dp,0.0_dp,1.0_dp)
    call scifort_studentized_range_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,3.0_dp,20.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'studentized_range finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'studentized_range nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = nct_censored_loglikelihood(data,5.0_dp,0.7_dp,0.0_dp,1.0_dp)
    call scifort_nct_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,5.0_dp,0.7_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'nct finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'nct loglikelihood native/C mismatch'
    expected = nct_censored_nnlf(data,5.0_dp,0.7_dp,0.0_dp,1.0_dp)
    call scifort_nct_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,5.0_dp,0.7_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'nct finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'nct nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = geninvgauss_censored_loglikelihood(data,0.5_dp,1.5_dp,0.0_dp,1.0_dp)
    call scifort_geninvgauss_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.5_dp,1.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'geninvgauss finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'geninvgauss loglikelihood native/C mismatch'
    expected = geninvgauss_censored_nnlf(data,0.5_dp,1.5_dp,0.0_dp,1.0_dp)
    call scifort_geninvgauss_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.5_dp,1.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'geninvgauss finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'geninvgauss nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = norminvgauss_censored_loglikelihood(data,2.0_dp,0.4_dp,0.0_dp,1.0_dp)
    call scifort_norminvgauss_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,2.0_dp,0.4_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'norminvgauss finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'norminvgauss loglikelihood native/C mismatch'
    expected = norminvgauss_censored_nnlf(data,2.0_dp,0.4_dp,0.0_dp,1.0_dp)
    call scifort_norminvgauss_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,2.0_dp,0.4_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'norminvgauss finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'norminvgauss nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = genhyperbolic_censored_loglikelihood(data,0.5_dp,2.0_dp,0.4_dp,0.0_dp,1.0_dp)
    call scifort_genhyperbolic_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.5_dp,2.0_dp,0.4_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'genhyperbolic finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'genhyperbolic loglikelihood native/C mismatch'
    expected = genhyperbolic_censored_nnlf(data,0.5_dp,2.0_dp,0.4_dp,0.0_dp,1.0_dp)
    call scifort_genhyperbolic_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.5_dp,2.0_dp,0.4_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'genhyperbolic finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'genhyperbolic nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = ncx2_censored_loglikelihood(data,3.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_ncx2_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,3.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'ncx2 finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'ncx2 loglikelihood native/C mismatch'
    expected = ncx2_censored_nnlf(data,3.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_ncx2_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,3.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'ncx2 finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'ncx2 nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = ncf_censored_loglikelihood(data,4.0_dp,7.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_ncf_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,4.0_dp,7.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'ncf finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'ncf loglikelihood native/C mismatch'
    expected = ncf_censored_nnlf(data,4.0_dp,7.0_dp,1.0_dp,0.0_dp,1.0_dp)
    call scifort_ncf_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,4.0_dp,7.0_dp,1.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'ncf finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'ncf nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = dpareto_lognorm_censored_loglikelihood(data,0.1_dp,0.8_dp,2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_dpareto_lognorm_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.1_dp,0.8_dp,2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'dpareto_lognorm finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'dpareto_lognorm loglikelihood native/C mismatch'
    expected = dpareto_lognorm_censored_nnlf(data,0.1_dp,0.8_dp,2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_dpareto_lognorm_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.1_dp,0.8_dp,2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'dpareto_lognorm finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'dpareto_lognorm nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = gausshyper_censored_loglikelihood(data,2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,1.0_dp)
    call scifort_gausshyper_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'gausshyper finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'gausshyper loglikelihood native/C mismatch'
    expected = gausshyper_censored_nnlf(data,2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,1.0_dp)
    call scifort_gausshyper_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,2.0_dp,3.0_dp,0.5_dp,0.4_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'gausshyper finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'gausshyper nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = kappa4_censored_loglikelihood(data,0.5_dp,0.2_dp,0.0_dp,1.0_dp)
    call scifort_kappa4_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.5_dp,0.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'kappa4 finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'kappa4 loglikelihood native/C mismatch'
    expected = kappa4_censored_nnlf(data,0.5_dp,0.2_dp,0.0_dp,1.0_dp)
    call scifort_kappa4_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.5_dp,0.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'kappa4 finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'kappa4 nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = crystalball_censored_loglikelihood(data,1.5_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_crystalball_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'crystalball finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'crystalball loglikelihood native/C mismatch'
    expected = crystalball_censored_nnlf(data,1.5_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_crystalball_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'crystalball finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'crystalball nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = gengamma_censored_loglikelihood(data,2.0_dp,-1.2_dp,0.0_dp,1.0_dp)
    call scifort_gengamma_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,2.0_dp,-1.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'gengamma finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'gengamma loglikelihood native/C mismatch'
    expected = gengamma_censored_nnlf(data,2.0_dp,-1.2_dp,0.0_dp,1.0_dp)
    call scifort_gengamma_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,2.0_dp,-1.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'gengamma finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'gengamma nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = truncnorm_censored_loglikelihood(data,-1.0_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncnorm_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,-1.0_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'truncnorm finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'truncnorm loglikelihood native/C mismatch'
    expected = truncnorm_censored_nnlf(data,-1.0_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncnorm_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,-1.0_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'truncnorm finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'truncnorm nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = truncweibull_min_censored_loglikelihood(data,1.5_dp,0.05_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncweibull_min_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,0.05_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'truncweibull_min finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'truncweibull_min loglikelihood native/C mismatch'
    expected = truncweibull_min_censored_nnlf(data,1.5_dp,0.05_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_truncweibull_min_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,0.05_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'truncweibull_min finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'truncweibull_min nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = f_censored_loglikelihood(data,4.0_dp,7.0_dp,0.0_dp,1.0_dp)
    call scifort_f_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,4.0_dp,7.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'f finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'f loglikelihood native/C mismatch'
    expected = f_censored_nnlf(data,4.0_dp,7.0_dp,0.0_dp,1.0_dp)
    call scifort_f_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,4.0_dp,7.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'f finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'f nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = jf_skew_t_censored_loglikelihood(data,2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_jf_skew_t_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'jf_skew_t finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'jf_skew_t loglikelihood native/C mismatch'
    expected = jf_skew_t_censored_nnlf(data,2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_jf_skew_t_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'jf_skew_t finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'jf_skew_t nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = loguniform_censored_loglikelihood(data,0.05_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_loguniform_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.05_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'loguniform finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'loguniform loglikelihood native/C mismatch'
    expected = loguniform_censored_nnlf(data,0.05_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_loguniform_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.05_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'loguniform finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'loguniform nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+1.0_dp
    left = [0.1_dp]+1.0_dp
    right = [0.65_dp]+1.0_dp
    lower = [0.2_dp,0.4_dp]+1.0_dp
    upper = [0.25_dp,0.5_dp]+1.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = truncpareto_censored_loglikelihood(data,1.5_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_truncpareto_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'truncpareto finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'truncpareto loglikelihood native/C mismatch'
    expected = truncpareto_censored_nnlf(data,1.5_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_truncpareto_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'truncpareto finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'truncpareto nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = johnsonsb_censored_loglikelihood(data,-0.3_dp,1.2_dp,0.0_dp,1.0_dp)
    call scifort_johnsonsb_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,-0.3_dp,1.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'johnsonsb finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'johnsonsb loglikelihood native/C mismatch'
    expected = johnsonsb_censored_nnlf(data,-0.3_dp,1.2_dp,0.0_dp,1.0_dp)
    call scifort_johnsonsb_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,-0.3_dp,1.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'johnsonsb finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'johnsonsb nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = johnsonsu_censored_loglikelihood(data,-0.3_dp,1.2_dp,0.0_dp,1.0_dp)
    call scifort_johnsonsu_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,-0.3_dp,1.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'johnsonsu finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'johnsonsu loglikelihood native/C mismatch'
    expected = johnsonsu_censored_nnlf(data,-0.3_dp,1.2_dp,0.0_dp,1.0_dp)
    call scifort_johnsonsu_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,-0.3_dp,1.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'johnsonsu finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'johnsonsu nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = genexpon_censored_loglikelihood(data,1.2_dp,0.7_dp,1.3_dp,0.0_dp,1.0_dp)
    call scifort_genexpon_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.2_dp,0.7_dp,1.3_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'genexpon finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'genexpon loglikelihood native/C mismatch'
    expected = genexpon_censored_nnlf(data,1.2_dp,0.7_dp,1.3_dp,0.0_dp,1.0_dp)
    call scifort_genexpon_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.2_dp,0.7_dp,1.3_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'genexpon finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'genexpon nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = exponweib_censored_loglikelihood(data,1.2_dp,1.5_dp,0.0_dp,1.0_dp)
    call scifort_exponweib_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.2_dp,1.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'exponweib finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'exponweib loglikelihood native/C mismatch'
    expected = exponweib_censored_nnlf(data,1.2_dp,1.5_dp,0.0_dp,1.0_dp)
    call scifort_exponweib_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.2_dp,1.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'exponweib finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'exponweib nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = mielke_censored_loglikelihood(data,2.0_dp,1.5_dp,0.0_dp,1.0_dp)
    call scifort_mielke_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,2.0_dp,1.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'mielke finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'mielke loglikelihood native/C mismatch'
    expected = mielke_censored_nnlf(data,2.0_dp,1.5_dp,0.0_dp,1.0_dp)
    call scifort_mielke_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,2.0_dp,1.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'mielke finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'mielke nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = powerlognorm_censored_loglikelihood(data,1.2_dp,0.8_dp,0.0_dp,1.0_dp)
    call scifort_powerlognorm_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.2_dp,0.8_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'powerlognorm finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'powerlognorm loglikelihood native/C mismatch'
    expected = powerlognorm_censored_nnlf(data,1.2_dp,0.8_dp,0.0_dp,1.0_dp)
    call scifort_powerlognorm_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.2_dp,0.8_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'powerlognorm finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'powerlognorm nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = betaprime_censored_loglikelihood(data,2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_betaprime_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'betaprime finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'betaprime loglikelihood native/C mismatch'
    expected = betaprime_censored_nnlf(data,2.0_dp,3.0_dp,0.0_dp,1.0_dp)
    call scifort_betaprime_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,2.0_dp,3.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'betaprime finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'betaprime nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = trapezoid_censored_loglikelihood(data,0.2_dp,0.7_dp,0.0_dp,1.0_dp)
    call scifort_trapezoid_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.2_dp,0.7_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'trapezoid finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'trapezoid loglikelihood native/C mismatch'
    expected = trapezoid_censored_nnlf(data,0.2_dp,0.7_dp,0.0_dp,1.0_dp)
    call scifort_trapezoid_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.2_dp,0.7_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'trapezoid finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'trapezoid nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = burr_censored_loglikelihood(data,1.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_burr_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'burr finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'burr loglikelihood native/C mismatch'
    expected = burr_censored_nnlf(data,1.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_burr_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'burr finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'burr nnlf native/C mismatch'
    exact = [0.15_dp,0.3_dp,0.55_dp]+0.0_dp
    left = [0.1_dp]+0.0_dp
    right = [0.65_dp]+0.0_dp
    lower = [0.2_dp,0.4_dp]+0.0_dp
    upper = [0.25_dp,0.5_dp]+0.0_dp
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = burr12_censored_loglikelihood(data,1.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_burr12_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'burr12 finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'burr12 loglikelihood native/C mismatch'
    expected = burr12_censored_nnlf(data,1.5_dp,2.0_dp,0.0_dp,1.0_dp)
    call scifort_burr12_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,2.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'burr12 finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'burr12 nnlf native/C mismatch'
end program test_censored_remaining_c_api
