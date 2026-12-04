! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
program test_distribution_batch
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_quiet_nan, ieee_value
    use, intrinsic :: iso_c_binding, only : c_int64_t
    use scifort_kinds, only : dp
    use scifort_random, only : rng_state, rng_seed
    use scifort_rng_c_bridge, only : rng_store_c_state
    use scifort_poisson_binom, only : ref_0 => poisson_binom_pmf
    use scifort_distribution_batch_bridge, only : batch_0 => poisson_binom_pmf
    use scifort_c_api_generated_distribution_batch, only : c_0 => scifort_poisson_binom_pmf_batch_f64
    use scifort_poisson_binom, only : ref_1 => poisson_binom_logpmf
    use scifort_distribution_batch_bridge, only : batch_1 => poisson_binom_logpmf
    use scifort_c_api_generated_distribution_batch, only : c_1 => scifort_poisson_binom_logpmf_batch_f64
    use scifort_poisson_binom, only : ref_2 => poisson_binom_cdf
    use scifort_distribution_batch_bridge, only : batch_2 => poisson_binom_cdf
    use scifort_c_api_generated_distribution_batch, only : c_2 => scifort_poisson_binom_cdf_batch_f64
    use scifort_poisson_binom, only : ref_3 => poisson_binom_sf
    use scifort_distribution_batch_bridge, only : batch_3 => poisson_binom_sf
    use scifort_c_api_generated_distribution_batch, only : c_3 => scifort_poisson_binom_sf_batch_f64
    use scifort_poisson_binom, only : ref_4 => poisson_binom_logcdf
    use scifort_distribution_batch_bridge, only : batch_4 => poisson_binom_logcdf
    use scifort_c_api_generated_distribution_batch, only : c_4 => scifort_poisson_binom_logcdf_batch_f64
    use scifort_poisson_binom, only : ref_5 => poisson_binom_logsf
    use scifort_distribution_batch_bridge, only : batch_5 => poisson_binom_logsf
    use scifort_c_api_generated_distribution_batch, only : c_5 => scifort_poisson_binom_logsf_batch_f64
    use scifort_poisson_binom, only : ref_6 => poisson_binom_ppf
    use scifort_distribution_batch_bridge, only : batch_6 => poisson_binom_ppf
    use scifort_c_api_generated_distribution_batch, only : c_6 => scifort_poisson_binom_ppf_batch_f64
    use scifort_poisson_binom, only : ref_7 => poisson_binom_isf
    use scifort_distribution_batch_bridge, only : batch_7 => poisson_binom_isf
    use scifort_c_api_generated_distribution_batch, only : c_7 => scifort_poisson_binom_isf_batch_f64
    use scifort_poisson_binom, only : ref_8 => poisson_binom_logpmf_derivative_p
    use scifort_distribution_batch_bridge, only : batch_8 => poisson_binom_logpmf_derivative_p
    use scifort_c_api_generated_distribution_batch, only : c_8 => scifort_poisson_binom_logpmf_derivative_p_batch_f64
    use scifort_normal_inverse_gamma, only : ref_9 => normal_inverse_gamma_pdf
    use scifort_distribution_batch_bridge, only : batch_9 => normal_inverse_gamma_pdf
    use scifort_c_api_generated_distribution_batch, only : c_9 => scifort_normal_inverse_gamma_pdf_batch_f64
    use scifort_normal_inverse_gamma, only : ref_10 => normal_inverse_gamma_logpdf
    use scifort_distribution_batch_bridge, only : batch_10 => normal_inverse_gamma_logpdf
    use scifort_c_api_generated_distribution_batch, only : c_10 => scifort_normal_inverse_gamma_logpdf_batch_f64
    use scifort_normal_inverse_gamma, only : ref_11 => normal_inverse_gamma_rvs
    use scifort_distribution_batch_bridge, only : batch_11 => normal_inverse_gamma_rvs
    use scifort_c_api_generated_distribution_batch, only : c_11 => scifort_normal_inverse_gamma_rvs_batch_f64
    implicit none
    type(rng_state) :: state, reference_state
    real(dp) :: p(3,4), k(4), probability(4), loc(4), value(4), expected(4), c_value(4)
    real(dp) :: gradient(3,4), expected_gradient(3,4), c_gradient(3,4)
    real(dp) :: mu(4), lmbda(4), a(4), b(4), x(4), s2(4), rx(4), rs2(4), cx(4), cs2(4)
    integer :: codes(4), c_codes(4), status, c_status, j
    integer(c_int64_t) :: serialized(6), snapshot(6), reference_snapshot(6)

    p = reshape([0.2_dp,0.5_dp,0.8_dp,0.1_dp,0.4_dp,0.9_dp, &
        0.3_dp,0.6_dp,0.8_dp,0.4_dp,0.7_dp,0.9_dp],[3,4])
    k = [0.0_dp,1.0_dp,2.0_dp,3.0_dp]
    probability = [0.0_dp,0.2_dp,0.8_dp,1.0_dp]
    loc = [0.0_dp,0.25_dp,-1.0_dp,2.0_dp]
    mu = [0.0_dp,0.1_dp,0.2_dp,0.3_dp]
    lmbda = [1.0_dp,2.0_dp,3.0_dp,4.0_dp]
    a = [1.0_dp,2.0_dp,3.0_dp,4.0_dp]
    b = [2.0_dp,3.0_dp,4.0_dp,5.0_dp]
    x = k
    s2 = [0.5_dp,1.0_dp,2.0_dp,3.0_dp]

    call batch_0(k,p,loc,value,codes,status)
    do j = 1, 4
        expected(j) = ref_0(k(j),p(:,j),loc(j))
    end do
    call c_0(3,4,k,p,loc,c_value,c_codes,c_status)
    call check(status == 0 .and. c_status == 0,'poisson_binom_pmf call status')
    call check(all(value == expected),'exact native values')
    call check(all(c_value == expected),'exact C values')
    call check(all(codes == 0) .and. all(c_codes == 0),'defined point flags')

    call batch_1(k,p,loc,value,codes,status)
    do j = 1, 4
        expected(j) = ref_1(k(j),p(:,j),loc(j))
    end do
    call c_1(3,4,k,p,loc,c_value,c_codes,c_status)
    call check(status == 0 .and. c_status == 0,'poisson_binom_logpmf call status')
    call check(all(value == expected),'exact native values')
    call check(all(c_value == expected),'exact C values')
    call check(all(codes == 0) .and. all(c_codes == 0),'defined point flags')

    call batch_2(k,p,loc,value,codes,status)
    do j = 1, 4
        expected(j) = ref_2(k(j),p(:,j),loc(j))
    end do
    call c_2(3,4,k,p,loc,c_value,c_codes,c_status)
    call check(status == 0 .and. c_status == 0,'poisson_binom_cdf call status')
    call check(all(value == expected),'exact native values')
    call check(all(c_value == expected),'exact C values')
    call check(all(codes == 0) .and. all(c_codes == 0),'defined point flags')

    call batch_3(k,p,loc,value,codes,status)
    do j = 1, 4
        expected(j) = ref_3(k(j),p(:,j),loc(j))
    end do
    call c_3(3,4,k,p,loc,c_value,c_codes,c_status)
    call check(status == 0 .and. c_status == 0,'poisson_binom_sf call status')
    call check(all(value == expected),'exact native values')
    call check(all(c_value == expected),'exact C values')
    call check(all(codes == 0) .and. all(c_codes == 0),'defined point flags')

    call batch_4(k,p,loc,value,codes,status)
    do j = 1, 4
        expected(j) = ref_4(k(j),p(:,j),loc(j))
    end do
    call c_4(3,4,k,p,loc,c_value,c_codes,c_status)
    call check(status == 0 .and. c_status == 0,'poisson_binom_logcdf call status')
    call check(all(value == expected),'exact native values')
    call check(all(c_value == expected),'exact C values')
    call check(all(codes == 0) .and. all(c_codes == 0),'defined point flags')

    call batch_5(k,p,loc,value,codes,status)
    do j = 1, 4
        expected(j) = ref_5(k(j),p(:,j),loc(j))
    end do
    call c_5(3,4,k,p,loc,c_value,c_codes,c_status)
    call check(status == 0 .and. c_status == 0,'poisson_binom_logsf call status')
    call check(all(value == expected),'exact native values')
    call check(all(c_value == expected),'exact C values')
    call check(all(codes == 0) .and. all(c_codes == 0),'defined point flags')

    call batch_6(probability,p,loc,value,codes,status)
    do j = 1, 4
        expected(j) = ref_6(probability(j),p(:,j),loc(j))
    end do
    call c_6(3,4,probability,p,loc,c_value,c_codes,c_status)
    call check(status == 0 .and. c_status == 0,'poisson_binom_ppf call status')
    call check(all(value == expected),'exact native values')
    call check(all(c_value == expected),'exact C values')
    call check(all(codes == 0) .and. all(c_codes == 0),'defined point flags')

    call batch_7(probability,p,loc,value,codes,status)
    do j = 1, 4
        expected(j) = ref_7(probability(j),p(:,j),loc(j))
    end do
    call c_7(3,4,probability,p,loc,c_value,c_codes,c_status)
    call check(status == 0 .and. c_status == 0,'poisson_binom_isf call status')
    call check(all(value == expected),'exact native values')
    call check(all(c_value == expected),'exact C values')
    call check(all(codes == 0) .and. all(c_codes == 0),'defined point flags')

    call batch_8(k,p,value,gradient,codes,status)
    do j = 1, 4
        call ref_8(k(j),p(:,j),expected(j),expected_gradient(:,j))
    end do
    call c_8(3,4,k,p,c_value,c_gradient,c_codes,c_status)
    call check(all(gradient == expected_gradient),'native gradient columns')
    call check(all(c_gradient == expected_gradient),'C gradient columns')
    call check(status == 0 .and. c_status == 0,'poisson_binom_logpmf_derivative_p call status')
    call check(all(value == expected),'exact native values')
    call check(all(c_value == expected),'exact C values')
    call check(all(codes == 0) .and. all(c_codes == 0),'defined point flags')

    call batch_9(x,s2,mu,lmbda,a,b,value,codes,status)
    expected = ref_9(x,s2,mu,lmbda,a,b)
    call c_9(4,x,s2,mu,lmbda,a,b,c_value,c_codes,c_status)
    call check(status == 0 .and. c_status == 0,'normal_inverse_gamma_pdf call status')
    call check(all(value == expected),'exact native values')
    call check(all(c_value == expected),'exact C values')
    call check(all(codes == 0) .and. all(c_codes == 0),'defined point flags')

    call batch_10(x,s2,mu,lmbda,a,b,value,codes,status)
    expected = ref_10(x,s2,mu,lmbda,a,b)
    call c_10(4,x,s2,mu,lmbda,a,b,c_value,c_codes,c_status)
    call check(status == 0 .and. c_status == 0,'normal_inverse_gamma_logpdf call status')
    call check(all(value == expected),'exact native values')
    call check(all(c_value == expected),'exact C values')
    call check(all(codes == 0) .and. all(c_codes == 0),'defined point flags')

    a(2) = -1.0_dp
    call rng_seed(state,12345)
    call rng_seed(reference_state,12345)
    call rng_store_c_state(state,serialized)
    call batch_11(state,mu,lmbda,a,b,x,s2,codes,status)
    do j = 1, 4
        call ref_11(reference_state,rx(j),rs2(j),mu(j),lmbda(j),a(j),b(j))
    end do
    call c_11(4,serialized,mu,lmbda,a,b,cx,cs2,c_codes,c_status)
    call check(all((x == rx) .or. (ieee_is_nan(x) .and. ieee_is_nan(rx))),'native paired x')
    call check(all((s2 == rs2) .or. (ieee_is_nan(s2) .and. ieee_is_nan(rs2))),'native paired s2')
    call check(all((cx == rx) .or. (ieee_is_nan(cx) .and. ieee_is_nan(rx))),'C paired x')
    call check(all((cs2 == rs2) .or. (ieee_is_nan(cs2) .and. ieee_is_nan(rs2))),'C paired s2')
    call rng_store_c_state(state,snapshot)
    call rng_store_c_state(reference_state,reference_snapshot)
    call check(all(snapshot == reference_snapshot),'native stream consumption')
    call check(all(serialized == reference_snapshot),'C stream consumption')
    call check(all(codes == [0,1,0,0]) .and. all(c_codes == codes),'invalid draw continues')
    call check(status == 0 .and. c_status == 0,'normal_inverse_gamma_rvs call status')

    value = 777.0_dp
    codes = 777
    call batch_0(k(1:3),p,loc,value,codes,status)
    call check(status == 1 .and. all(value == 777.0_dp) .and. all(codes == 777),'shape rejection storage')
    call batch_0(k(1:0),p(:,1:0),loc(1:0),value(1:0),codes(1:0),status)
    call check(status == 0,'empty probability batch')
    p(1,2) = ieee_value(0.0_dp,ieee_quiet_nan)
    call batch_0(k,p,loc,value,codes,status)
    call check(status == 0 .and. all(codes == [0,1,0,0]),'bad probability vector continues')
    call rng_store_c_state(state,snapshot)
    call batch_11(state,mu(1:0),lmbda(1:0),a(1:0),b(1:0),x(1:0),s2(1:0),codes(1:0),status)
    call rng_store_c_state(state,reference_snapshot)
    call check(status == 0 .and. all(snapshot == reference_snapshot),'empty draw stream')
    print *, 'test_distribution_batch: PASS'
contains
    subroutine check(condition,label)
        logical, intent(in) :: condition !! assertion expected to hold
        character(len=*), intent(in) :: label !! diagnostic describing the assertion
        if (.not. condition) then
            print *, 'FAIL: ',label
            error stop 1
        end if
    end subroutine check
end program test_distribution_batch
