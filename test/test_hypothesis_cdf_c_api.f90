! SPDX-License-Identifier: MIT
program test_hypothesis_cdf_c_api
    use, intrinsic :: iso_c_binding, only : c_int, c_double, c_ptr, c_funloc, c_null_ptr
    use scifort_kinds, only : dp
    use scifort_goodness_of_fit, only : ks_1samp, kstest, cramervonmises, &
        kstest_result, significance_result
    use scifort_c_api_generated_hypothesis_cdf
    implicit none
    real(dp) :: x(4,1), statistic(1), pvalue(1), location(1)
    integer :: sign(1), status, mode
    type(kstest_result) :: k
    type(significance_result) :: c
    x(:,1) = [0.1_dp,0.3_dp,0.55_dp,0.8_dp]
    do mode=1,3
        select case(mode)
        case(1)
            call scifort_ks_1samp_cdf_callback_slices_f64( &
                4,1,x,c_funloc(c_cdf),c_null_ptr,0,1,0,statistic,pvalue,location,sign,status)
            k = ks_1samp(x(:,1),cdf,method='exact')
        case(2)
            call scifort_kstest_cdf_callback_slices_f64( &
                4,1,x,c_funloc(c_cdf),c_null_ptr,0,1,0,statistic,pvalue,location,sign,status)
            k = kstest(x(:,1),cdf,method='exact')
        case(3)
            call scifort_cramervonmises_cdf_callback_slices_f64( &
                4,1,x,c_funloc(c_cdf),c_null_ptr,0,statistic,pvalue,status)
            c = cramervonmises(x(:,1),cdf)
        end select
        if (status /= 0) error stop 1
        if (mode == 3) then
            if (statistic(1) /= c%statistic .or. pvalue(1) /= c%pvalue) error stop 2
        else
            if (statistic(1) /= k%statistic .or. pvalue(1) /= k%pvalue) error stop 3
            if (location(1) /= k%statistic_location .or. sign(1) /= k%statistic_sign) error stop 4
        end if
    end do
    print '(a)', 'test_hypothesis_cdf_c_api: PASS'
contains
    function cdf(x) result(p)
        real(dp), intent(in) :: x !! point in the unit interval for this test
        real(dp) :: p
        p = x*x
    end function
    function c_cdf(x,context) result(p) bind(c)
        real(c_double), value, intent(in) :: x !! reference-CDF evaluation point
        type(c_ptr), value, intent(in) :: context !! unused caller context
        real(c_double) :: p
        p = x*x
    end function
end program
