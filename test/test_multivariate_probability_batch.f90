! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
program test_multivariate_probability_batch
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_quiet_nan, ieee_value
    use, intrinsic :: iso_c_binding, only : c_int64_t
    use scifort_kinds, only : dp
    use scifort_random, only : rng_state, rng_seed
    use scifort_rng_c_bridge, only : rng_store_c_state
    use scifort_multivariate_probability_batch_bridge, only : normal_cdf, normal_logcdf, &
        t_cdf, normal_box, t_box
    use scifort_multivariate_normal, only : multivariate_normal_cdf, multivariate_normal_logcdf
    use scifort_multivariate_t, only : multivariate_t_cdf
    use scifort_multivariate_integration, only : qmvn_box, qmvt_box
    use scifort_c_api_generated_multivariate_probability_batch, only : &
        scifort_multivariate_normal_cdf_batch_f64, scifort_multivariate_normal_logcdf_batch_f64, &
        scifort_multivariate_t_cdf_batch_f64, scifort_multivariate_normal_box_batch_f64, &
        scifort_multivariate_t_box_batch_f64
    implicit none
    type(rng_state) :: batch_state, reference_state
    real(dp) :: cov(2,2,3), x(2,3), mean(2,3), low(2,3), df(3)
    real(dp) :: values(3), expected(3), errors(3), expected_error(3)
    integer :: points(3), expected_points(3), codes(3), expected_codes(3), status, j, operation
    integer(c_int64_t) :: snapshot(6), reference_snapshot(6)
    integer(c_int64_t) :: c_state(6)
    real(dp) :: c_values(3), c_errors(3)
    integer :: c_points(3), c_codes(3), c_status

    cov(:,:,1) = reshape([1.0_dp,0.3_dp,0.3_dp,2.0_dp],[2,2])
    cov(:,:,2) = cov(:,:,1)
    cov(:,:,3) = cov(:,:,1)
    x = reshape([0.2_dp,0.5_dp,0.8_dp,1.0_dp,1.2_dp,1.5_dp],[2,3])
    low = -2.0_dp
    mean = 0.1_dp
    df = [1.0_dp,5.0_dp,100.0_dp]
    ! Every operation must match individual native calls and exact stream consumption.
    do operation = 1, 5
        call rng_seed(batch_state,12345)
        call rng_seed(reference_state,12345)
        call rng_store_c_state(batch_state,c_state)
        select case(operation)
        case(1)
            call normal_cdf(batch_state,cov,x,mean,low,2000,1.0e-5_dp,.false., &
                1.0e-5_dp,values,codes,status)
        case(2)
            call normal_logcdf(batch_state,cov,x,mean,low,2000,1.0e-5_dp,.false., &
                1.0e-5_dp,values,codes,status)
        case(3)
            call t_cdf(batch_state,cov,x,mean,low,df,2000,.false.,values,codes,status)
        case(4)
            call normal_box(batch_state,cov,low,x,2000,1.0e-5_dp,values,errors,points,codes,status)
        case(5)
            call t_box(batch_state,cov,low,x,df,2000,1.0e-5_dp,values,errors,points,codes,status)
        end select
        call check(status == 0,'batch call status')
        do j = 1, 3
            select case(operation)
            case(1)
                expected(j) = multivariate_normal_cdf(x(:,j),mean(:,j),cov(:,:,j), &
                    .false.,2000,1.0e-5_dp,1.0e-5_dp,low(:,j),reference_state)
                expected_codes(j) = 0
            case(2)
                expected(j) = multivariate_normal_logcdf(x(:,j),mean(:,j),cov(:,:,j), &
                    .false.,2000,1.0e-5_dp,1.0e-5_dp,low(:,j),reference_state)
                expected_codes(j) = 0
            case(3)
                expected(j) = multivariate_t_cdf(x(:,j),mean(:,j),cov(:,:,j),df(j), &
                    .false.,2000,low(:,j),reference_state)
                expected_codes(j) = 0
            case(4)
                call qmvn_box(cov(:,:,j),low(:,j),x(:,j),expected(j),expected_error(j), &
                    expected_points(j),expected_codes(j),reference_state,2000,1.0e-5_dp)
            case(5)
                call qmvt_box(cov(:,:,j),low(:,j),x(:,j),df(j),expected(j),expected_error(j), &
                    expected_points(j),expected_codes(j),reference_state,2000,1.0e-5_dp)
            end select
        end do
        call check(all(values == expected),'exact native values')
        call check(all(codes == expected_codes),'native per-point statuses')
        if (operation >= 4) then
            call check(all(errors == expected_error),'exact native error estimates')
            call check(all(points == expected_points),'exact native sample counts')
        end if
        call rng_store_c_state(batch_state,snapshot)
        call rng_store_c_state(reference_state,reference_snapshot)
        call check(all(snapshot == reference_snapshot),'exact native RNG advancement')
        select case(operation)
        case(1)
            call scifort_multivariate_normal_cdf_batch_f64(2,3,c_state,cov,x,mean,low,2000, &
                1.0e-5_dp,0,1.0e-5_dp,c_values,c_codes,c_status)
        case(2)
            call scifort_multivariate_normal_logcdf_batch_f64(2,3,c_state,cov,x,mean,low,2000, &
                1.0e-5_dp,0,1.0e-5_dp,c_values,c_codes,c_status)
        case(3)
            call scifort_multivariate_t_cdf_batch_f64(2,3,c_state,cov,x,mean,low,df,2000, &
                0,c_values,c_codes,c_status)
        case(4)
            call scifort_multivariate_normal_box_batch_f64(2,3,c_state,cov,low,x,2000, &
                1.0e-5_dp,c_values,c_errors,c_points,c_codes,c_status)
        case(5)
            call scifort_multivariate_t_box_batch_f64(2,3,c_state,cov,low,x,df,2000, &
                1.0e-5_dp,c_values,c_errors,c_points,c_codes,c_status)
        end select
        call check(c_status == 0 .and. all(c_codes == expected_codes),'C statuses')
        call check(all(c_values == expected),'exact C/native values')
        call check(all(c_state == reference_snapshot),'exact C/native state')
        if (operation >= 4) then
            call check(all(c_errors == expected_error),'exact C/native error estimates')
            call check(all(c_points == expected_points),'exact C/native sample counts')
        end if
    end do

    ! Invalid middle points retain their NaN and later points are still evaluated.
    x(1,2) = ieee_value(0.0_dp,ieee_quiet_nan)
    call normal_cdf(batch_state,cov,x,mean,low,2000,1.0e-5_dp,.false., &
        1.0e-5_dp,values,codes,status)
    call check(status == 0 .and. all(codes == [0,1,0]),'invalid middle point continues')
    call check(ieee_is_nan(values(2)) .and. .not. ieee_is_nan(values(3)),'NaN preserved')

    ! A mismatched native extent must be rejected before changing state or storage.
    call rng_store_c_state(batch_state,snapshot)
    values = -777.0_dp
    codes = -777
    call normal_cdf(batch_state,cov,x,mean(:,1:2),low,2000,1.0e-5_dp,.false., &
        1.0e-5_dp,values,codes,status)
    call check(status == 1,'native shape guard')
    call check(all(values == -777.0_dp) .and. all(codes == -777),'native failure storage')
    call rng_store_c_state(batch_state,reference_snapshot)
    call check(all(snapshot == reference_snapshot),'native failure state')

    ! Empty batches do not inspect numerical options or advance the stream.
    call t_box(batch_state,cov(:,:,1:0),low(:,1:0),x(:,1:0),df(1:0),0,-1.0_dp, &
        values(1:0),errors(1:0),points(1:0),codes(1:0),status)
    call check(status == 0,'empty native batch')
    call rng_store_c_state(batch_state,reference_snapshot)
    call check(all(snapshot == reference_snapshot),'empty native state')
    print *, 'test_multivariate_probability_batch: PASS'
contains
    subroutine check(condition,label)
        logical, intent(in) :: condition !! assertion expected to hold
        character(len=*), intent(in) :: label !! diagnostic describing the assertion
        if (.not. condition) then
            print *, 'FAIL: ',label
            error stop 1
        end if
    end subroutine check
end program test_multivariate_probability_batch
