! SPDX-License-Identifier: MIT
program test_integer_shape_validation
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_quiet_nan, &
        ieee_positive_inf, ieee_negative_inf
    use scifort_kinds, only: dp
    use scifort_irwinhall
    use scifort_ksone
    implicit none
    real(dp) :: invalid(9), n, values(18)
    integer :: i

    invalid = [ieee_value(0.0_dp, ieee_quiet_nan), &
        ieee_value(0.0_dp, ieee_positive_inf), ieee_value(0.0_dp, ieee_negative_inf), &
        0.0_dp, 0.5_dp, 2.5_dp, real(huge(0), dp), real(huge(0), dp)+1.0_dp, huge(1.0_dp)]
    do i = 1, size(invalid)
        n = invalid(i)
        values = [irwinhall_pdf(0.3_dp, n), irwinhall_logpdf(0.3_dp, n), &
            irwinhall_cdf(0.3_dp, n), irwinhall_sf(0.3_dp, n), &
            irwinhall_logcdf(0.3_dp, n), irwinhall_logsf(0.3_dp, n), &
            irwinhall_ppf(0.3_dp, n), irwinhall_isf(0.3_dp, n), &
            irwinhall_logpdf_derivative(0.3_dp, n), &
            ksone_pdf(0.3_dp, n), ksone_logpdf(0.3_dp, n), &
            ksone_cdf(0.3_dp, n), ksone_sf(0.3_dp, n), &
            ksone_logcdf(0.3_dp, n), ksone_logsf(0.3_dp, n), &
            ksone_ppf(0.3_dp, n), ksone_isf(0.3_dp, n), ksone_logpdf_derivative(0.3_dp, n)]
        if (.not. all(ieee_is_nan(values))) then
            print *, 'FAIL invalid integer shape case ', i
            error stop 1
        end if
    end do
    if (abs(irwinhall_pdf(0.3_dp, 1.0_dp)-1.0_dp) > 1.0e-15_dp) error stop 2
    if (abs(ksone_cdf(0.3_dp, 1.0_dp)-0.3_dp) > 1.0e-15_dp) error stop 3
    print *, 'integer shape validation: PASS'
end program test_integer_shape_validation
