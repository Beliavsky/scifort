! SPDX-License-Identifier: MIT
program test_zeta_integral_special_c_api
    use, intrinsic :: iso_c_binding, only : c_size_t, c_int, c_loc
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite, &
        ieee_value, ieee_quiet_nan, ieee_positive_inf
    use scifort_kinds, only : dp
    use scifort_zeta, only : &
        zeta, &
        riemann_zeta => zeta, &
        zetac, &
        hurwitz_zeta, &
        hurwitz_zeta_derivative
    use scifort_exponential_integrals, only : &
        exp1, &
        expi, &
        expn, sici, shichi
    use scifort_integrals_bridge, only : integrals_sici_array, integrals_shichi_array
    use scifort_c_api_generated_integrals
    use scifort_c_api_generated_distribution_special
    implicit none
    real(dp), target :: args(5,4), actual(5)
    real(dp) :: expected(5), scalar, nan, pinf
    real(dp) :: a(5), b(5), c(5), d(5), u, v
    integer :: native_status
    integer(c_int) :: status
    integer :: i, cases

    nan = ieee_value(1.0_dp, ieee_quiet_nan)
    pinf = ieee_value(1.0_dp, ieee_positive_inf)
    cases = 0

    ! zeta
    args(:,1) = 2.5_dp
    args(:,2) = 1.3_dp
    args(:,1) = [2.5_dp, 2.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = zeta(args(i,1), args(i,2))
        scalar = scifort_zeta_f64(args(i,1), 1.3_dp)
        call compare_one('zeta scalar', expected(i), scalar)
    end do
    call scifort_zeta_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        1.3_dp, c_loc(actual), status)
    call compare('zeta uniform')
    args(2,2) = 1.31_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = zeta(args(i,1), args(i,2))
    end do
    call scifort_zeta_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('zeta elementwise')

    ! riemann_zeta
    args(:,1) = 2.5_dp
    args(:,1) = [2.5_dp, 2.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = riemann_zeta(args(i,1))
        scalar = scifort_riemann_zeta_f64(args(i,1))
        call compare_one('riemann_zeta scalar', expected(i), scalar)
    end do
    call scifort_riemann_zeta_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('riemann_zeta uniform')
    do i = 1, 5
        expected(i) = riemann_zeta(args(i,1))
    end do
    call scifort_riemann_zeta_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('riemann_zeta elementwise')

    ! zetac
    args(:,1) = 2.5_dp
    args(:,1) = [2.5_dp, 2.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = zetac(args(i,1))
        scalar = scifort_zetac_f64(args(i,1))
        call compare_one('zetac scalar', expected(i), scalar)
    end do
    call scifort_zetac_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('zetac uniform')
    do i = 1, 5
        expected(i) = zetac(args(i,1))
    end do
    call scifort_zetac_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('zetac elementwise')

    ! hurwitz_zeta
    args(:,1) = 2.5_dp
    args(:,2) = 1.3_dp
    args(:,1) = [2.5_dp, 2.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = hurwitz_zeta(args(i,1), args(i,2))
        scalar = scifort_hurwitz_zeta_f64(args(i,1), 1.3_dp)
        call compare_one('hurwitz_zeta scalar', expected(i), scalar)
    end do
    call scifort_hurwitz_zeta_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        1.3_dp, c_loc(actual), status)
    call compare('hurwitz_zeta uniform')
    args(2,2) = 1.31_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = hurwitz_zeta(args(i,1), args(i,2))
    end do
    call scifort_hurwitz_zeta_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('hurwitz_zeta elementwise')

    ! hurwitz_zeta_derivative
    args(:,1) = 2.5_dp
    args(:,2) = 1.3_dp
    args(:,1) = [2.5_dp, 2.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = hurwitz_zeta_derivative(args(i,1), args(i,2))
        scalar = scifort_hurwitz_zeta_derivative_f64(args(i,1), 1.3_dp)
        call compare_one('hurwitz_zeta_derivative scalar', expected(i), scalar)
    end do
    call scifort_hurwitz_zeta_derivative_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        1.3_dp, c_loc(actual), status)
    call compare('hurwitz_zeta_derivative uniform')
    args(2,2) = 1.31_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = hurwitz_zeta_derivative(args(i,1), args(i,2))
    end do
    call scifort_hurwitz_zeta_derivative_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('hurwitz_zeta_derivative elementwise')

    ! exp1
    args(:,1) = 0.7_dp
    args(:,1) = [0.7_dp, 0.71_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = exp1(args(i,1))
        scalar = scifort_exp1_f64(args(i,1))
        call compare_one('exp1 scalar', expected(i), scalar)
    end do
    call scifort_exp1_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('exp1 uniform')
    do i = 1, 5
        expected(i) = exp1(args(i,1))
    end do
    call scifort_exp1_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('exp1 elementwise')

    ! expi
    args(:,1) = 0.7_dp
    args(:,1) = [0.7_dp, 0.71_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = expi(args(i,1))
        scalar = scifort_expi_f64(args(i,1))
        call compare_one('expi scalar', expected(i), scalar)
    end do
    call scifort_expi_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('expi uniform')
    do i = 1, 5
        expected(i) = expi(args(i,1))
    end do
    call scifort_expi_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('expi elementwise')

    ! expn
    args(:,1) = 2.0_dp
    args(:,2) = 0.7_dp
    args(:,1) = [2.0_dp, 2.01_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        ! Fixed rows contain fractional or nonfinite integer arguments.
        if (i == 2 .or. i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = expn(int(args(i,1)), args(i,2))
        end if
        scalar = scifort_expn_f64(args(i,1), 0.7_dp)
        call compare_one('expn scalar', expected(i), scalar)
    end do
    call scifort_expn_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.7_dp, c_loc(actual), status)
    call compare('expn uniform')
    args(2,2) = 0.71_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        ! Fixed rows contain fractional or nonfinite integer arguments.
        if (i == 2 .or. i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = expn(int(args(i,1)), args(i,2))
        end if
    end do
    call scifort_expn_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('expn elementwise')

    args(:,1) = [0.0_dp, 1.0_dp, -1.0_dp, nan, pinf]
    call sici(args(:,1), a, b)
    call scifort_sici_array_f64(5_c_int, args(:,1), c, d, status)
    if (status /= 0) stop 3
    do i = 1, 5
        call compare_one('pair first array', a(i), c(i))
        call compare_one('pair second array', b(i), d(i))
        call scifort_sici_f64(args(i,1), u, v, status)
        if (status /= 0) stop 4
        call compare_one('pair first scalar', a(i), u)
        call compare_one('pair second scalar', b(i), v)
    end do
    call integrals_sici_array(args(:,1), c(:4), d, native_status)
    if (native_status /= 1) stop 5
    call integrals_sici_array(args(:0,1), c(:0), d(:0), native_status)
    if (native_status /= 0) stop 6
    call shichi(args(:,1), a, b)
    call scifort_shichi_array_f64(5_c_int, args(:,1), c, d, status)
    if (status /= 0) stop 3
    do i = 1, 5
        call compare_one('pair first array', a(i), c(i))
        call compare_one('pair second array', b(i), d(i))
        call scifort_shichi_f64(args(i,1), u, v, status)
        if (status /= 0) stop 4
        call compare_one('pair first scalar', a(i), u)
        call compare_one('pair second scalar', b(i), v)
    end do
    call integrals_shichi_array(args(:,1), c(:4), d, native_status)
    if (native_status /= 1) stop 5
    call integrals_shichi_array(args(:0,1), c(:0), d(:0), native_status)
    if (native_status /= 0) stop 6
    print '(a,i0)', 'zeta/integral native/C values: ', cases
contains
    subroutine compare(label)
        character(*), intent(in) :: label !! function and calling form
        integer :: j
        if (status /= 0) stop 1
        do j = 1, 5
            call compare_one(label, expected(j), actual(j))
        end do
    end subroutine compare

    subroutine compare_one(label, wanted, got)
        character(*), intent(in) :: label !! check description
        real(dp), intent(in) :: wanted !! native reference result
        real(dp), intent(in) :: got !! foreign calling-form result
        if (ieee_is_nan(wanted) .and. ieee_is_nan(got)) then
            cases = cases + 1
            return
        end if
        if (wanted /= got) then
            print *, label, ': mismatch', wanted, got
            stop 2
        end if
        cases = cases + 1
    end subroutine compare_one
end program test_zeta_integral_special_c_api
