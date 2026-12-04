! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
program test_multivariate_parameters_batch
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_quiet_nan, ieee_value
    use scifort_kinds, only : dp
    use scifort_multivariate_parameters_batch_bridge, only : normal_fit, normal_marginal, t_marginal
    use scifort_multivariate_normal, only : multivariate_normal_fit, multivariate_normal_marginal
    use scifort_multivariate_t, only : multivariate_t_marginal
    use scifort_c_api_generated_multivariate_parameters_batch, only : &
        scifort_multivariate_normal_fit_batch_f64, &
        scifort_multivariate_normal_marginal_batch_f64, scifort_multivariate_t_marginal_batch_f64
    implicit none
    real(dp) :: data(3,4,3), mean(3,3), cov(3,3,3), fm(3,3), fc(3,3,3)
    real(dp) :: expected_mean(3,3), expected_cov(3,3,3), c_mean(3,3), c_cov(3,3,3)
    real(dp) :: mm(2,3), mc(2,2,3), em(2,3), ec(2,2,3), cm(2,3), cc(2,2,3)
    integer :: indices(2,3), codes(3), expected_codes(3), c_codes(3), status, c_status, i, j, mode

    data = reshape([(real(i,dp)/10.0_dp,i=1,36)],[3,4,3])
    fm = 0.25_dp
    do j = 1, 3
        fc(:,:,j) = reshape([2.0_dp,0.2_dp,0.3_dp,99.0_dp,3.0_dp,0.4_dp, &
            88.0_dp,77.0_dp,4.0_dp],[3,3])
    end do
    do mode = 0, 3
        select case(mode)
        case(0)
            call normal_fit(data,mean,cov,codes,status)
        case(1)
            call normal_fit(data,mean,cov,codes,status,fixed_mean=fm)
        case(2)
            call normal_fit(data,mean,cov,codes,status,fixed_cov=fc)
        case(3)
            call normal_fit(data,mean,cov,codes,status,fm,fc)
        end select
        call check(status == 0,'native fit batch status')
        do j = 1, 3
            select case(mode)
            case(0)
                call multivariate_normal_fit(data(:,:,j),expected_mean(:,j),expected_cov(:,:,j), &
                    expected_codes(j))
            case(1)
                call multivariate_normal_fit(data(:,:,j),expected_mean(:,j),expected_cov(:,:,j), &
                    expected_codes(j),fixed_mean=fm(:,j))
            case(2)
                call multivariate_normal_fit(data(:,:,j),expected_mean(:,j),expected_cov(:,:,j), &
                    expected_codes(j),fixed_cov=fc(:,:,j))
            case(3)
                call multivariate_normal_fit(data(:,:,j),expected_mean(:,j),expected_cov(:,:,j), &
                    expected_codes(j),fm(:,j),fc(:,:,j))
            end select
        end do
        call check(all(mean == expected_mean) .and. all(cov == expected_cov),'native fit values')
        call check(all(codes == expected_codes),'native fit statuses')
        call scifort_multivariate_normal_fit_batch_f64(3,4,3,data,c_mean,c_cov,c_codes,c_status, &
            modulo(mode,2),fm,mode/2,fc)
        call check(c_status == 0 .and. all(c_codes == expected_codes),'C fit statuses')
        call check(all(c_mean == expected_mean) .and. all(c_cov == expected_cov),'C fit values')
    end do

    indices = reshape([3,1,2,3,1,2],[2,3])
    do mode = 1, 2
        if (mode == 1) then
            call normal_marginal(indices,mean,fc,mm,mc,codes,status)
            call scifort_multivariate_normal_marginal_batch_f64(3,2,3,indices,mean,fc, &
                cm,cc,c_codes,c_status)
        else
            call t_marginal(indices,mean,fc,mm,mc,codes,status)
            call scifort_multivariate_t_marginal_batch_f64(3,2,3,indices,mean,fc, &
                cm,cc,c_codes,c_status)
        end if
        do j = 1, 3
            if (mode == 1) then
                call multivariate_normal_marginal(indices(:,j),mean(:,j),fc(:,:,j), &
                    em(:,j),ec(:,:,j),expected_codes(j))
            else
                call multivariate_t_marginal(indices(:,j),mean(:,j),fc(:,:,j), &
                    em(:,j),ec(:,:,j),expected_codes(j))
            end if
        end do
        call check(status == 0 .and. c_status == 0,'marginal call statuses')
        call check(all(codes == expected_codes) .and. all(c_codes == expected_codes),'marginal point statuses')
        call check(all(mm == em) .and. all(mc == ec),'native marginal values')
        call check(all(cm == em) .and. all(cc == ec),'C marginal values')
    end do

    indices(:,2) = [1,1]
    call normal_marginal(indices,mean,fc,mm,mc,codes,status)
    call check(status == 0 .and. all(codes == [0,2,0]),'duplicate middle indices continue')
    call check(all(ieee_is_nan(mm(:,2))) .and. all(ieee_is_nan(mc(:,:,2))),'failed marginal NaNs')
    call check(all(mm(:,3) == em(:,3)),'later marginal evaluated')

    fc(1,1,2) = -1.0_dp
    call normal_fit(data,mean,cov,codes,status,fixed_cov=fc)
    call check(status == 0 .and. all(codes == [0,2,0]),'bad fixed covariance continues')
    call check(all(.not. ieee_is_nan(mean(:,2))) .and. all(ieee_is_nan(cov(:,:,2))), &
        'native partial mean retained')
    fm(1,2) = ieee_value(0.0_dp,ieee_quiet_nan)
    call normal_fit(data,mean,cov,codes,status,fixed_mean=fm)
    call check(status == 0 .and. all(codes == [0,2,0]),'bad fixed mean continues')
    call check(all(ieee_is_nan(mean(:,2))) .and. all(ieee_is_nan(cov(:,:,2))),'bad fixed mean NaNs')

    mean = -777.0_dp
    cov = -777.0_dp
    codes = -777
    call normal_fit(data,mean,cov,codes,status,fixed_mean=fm(:,1:2))
    call check(status == 1,'optional fixed mean shape guard')
    call check(all(mean == -777.0_dp) .and. all(cov == -777.0_dp),'rejected fit output storage')
    call check(all(codes == -777),'rejected fit status storage')
    call t_marginal(indices,mean,fc,mm(:,1:2),mc,codes,status)
    call check(status == 1 .and. all(codes == -777),'marginal output shape guard')

    call normal_fit(data(:,:,1:0),mean(:,1:0),cov(:,:,1:0),codes(1:0),status, &
        fm(:,1:0),fc(:,:,1:0))
    call check(status == 0,'empty fit with fixed parameters')
    call normal_fit(data(:,1:0,1:0),mean(:,1:0),cov(:,:,1:0),codes(1:0),status)
    call check(status == 1,'empty observation axis rejected even for empty batch')
    call normal_marginal(indices(:,1:0),mean(:,1:0),fc(:,:,1:0),mm(:,1:0),mc(:,:,1:0), &
        codes(1:0),status)
    call check(status == 0,'empty marginal batch')
    print *, 'test_multivariate_parameters_batch: PASS'
contains
    subroutine check(condition,label)
        logical, intent(in) :: condition !! assertion expected to hold
        character(len=*), intent(in) :: label !! diagnostic describing the assertion
        if (.not. condition) then
            print *, 'FAIL: ',label
            error stop 1
        end if
    end subroutine check
end program test_multivariate_parameters_batch
