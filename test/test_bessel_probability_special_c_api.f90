! SPDX-License-Identifier: MIT
program test_bessel_probability_special_c_api
    use, intrinsic :: iso_c_binding, only : c_size_t, c_int, c_loc
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite, &
        ieee_value, ieee_quiet_nan, ieee_positive_inf
    use scifort_kinds, only : dp
    use scifort_error_fresnel, only : &
        dawsn, &
        erfi, &
        erfcx
    use scifort_bessel_classic, only : &
        i0, &
        i1, &
        j0, &
        j1, &
        k0, &
        k0e, &
        k1, &
        k1e, &
        y0, &
        y1
    use scifort_bessel_order, only : &
        iv, &
        ive, &
        kn, &
        kv, &
        kve, &
        yn
    use scifort_bessel_i, only : &
        besseli_ratio, &
        log_besseli_scaled
    use scifort_bessel_k, only : &
        log_besselk, &
        log_besselk_scaled, &
        log_besselk_order_derivative, &
        besselk_log_derivative_x
    use scifort_c_api_generated_distribution_special
    implicit none
    real(dp), target :: args(5,4), actual(5)
    real(dp) :: expected(5), scalar, nan, pinf
    integer(c_int) :: status
    integer :: i, cases

    nan = ieee_value(1.0_dp, ieee_quiet_nan)
    pinf = ieee_value(1.0_dp, ieee_positive_inf)
    cases = 0

    ! dawsn
    args(:,1) = 0.3_dp
    args(:,1) = [0.3_dp, 0.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = dawsn(args(i,1))
        scalar = scifort_dawsn_f64(args(i,1))
        call compare_one('dawsn scalar', expected(i), scalar)
    end do
    call scifort_dawsn_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('dawsn uniform')
    do i = 1, 5
        expected(i) = dawsn(args(i,1))
    end do
    call scifort_dawsn_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('dawsn elementwise')

    ! erfi
    args(:,1) = 0.3_dp
    args(:,1) = [0.3_dp, 0.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = erfi(args(i,1))
        scalar = scifort_erfi_f64(args(i,1))
        call compare_one('erfi scalar', expected(i), scalar)
    end do
    call scifort_erfi_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('erfi uniform')
    do i = 1, 5
        expected(i) = erfi(args(i,1))
    end do
    call scifort_erfi_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('erfi elementwise')

    ! erfcx
    args(:,1) = 0.3_dp
    args(:,1) = [0.3_dp, 0.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = erfcx(args(i,1))
        scalar = scifort_erfcx_f64(args(i,1))
        call compare_one('erfcx scalar', expected(i), scalar)
    end do
    call scifort_erfcx_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('erfcx uniform')
    do i = 1, 5
        expected(i) = erfcx(args(i,1))
    end do
    call scifort_erfcx_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('erfcx elementwise')

    ! i0
    args(:,1) = 2.3_dp
    args(:,1) = [2.3_dp, 2.3099999999999996_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = i0(args(i,1))
        scalar = scifort_i0_f64(args(i,1))
        call compare_one('i0 scalar', expected(i), scalar)
    end do
    call scifort_i0_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('i0 uniform')
    do i = 1, 5
        expected(i) = i0(args(i,1))
    end do
    call scifort_i0_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('i0 elementwise')

    ! i1
    args(:,1) = 2.3_dp
    args(:,1) = [2.3_dp, 2.3099999999999996_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = i1(args(i,1))
        scalar = scifort_i1_f64(args(i,1))
        call compare_one('i1 scalar', expected(i), scalar)
    end do
    call scifort_i1_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('i1 uniform')
    do i = 1, 5
        expected(i) = i1(args(i,1))
    end do
    call scifort_i1_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('i1 elementwise')

    ! j0
    args(:,1) = 0.7_dp
    args(:,1) = [0.7_dp, 0.71_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = j0(args(i,1))
        scalar = scifort_j0_f64(args(i,1))
        call compare_one('j0 scalar', expected(i), scalar)
    end do
    call scifort_j0_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('j0 uniform')
    do i = 1, 5
        expected(i) = j0(args(i,1))
    end do
    call scifort_j0_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('j0 elementwise')

    ! j1
    args(:,1) = 0.7_dp
    args(:,1) = [0.7_dp, 0.71_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = j1(args(i,1))
        scalar = scifort_j1_f64(args(i,1))
        call compare_one('j1 scalar', expected(i), scalar)
    end do
    call scifort_j1_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('j1 uniform')
    do i = 1, 5
        expected(i) = j1(args(i,1))
    end do
    call scifort_j1_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('j1 elementwise')

    ! k0
    args(:,1) = 2.3_dp
    args(:,1) = [2.3_dp, 2.3099999999999996_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = k0(args(i,1))
        scalar = scifort_k0_f64(args(i,1))
        call compare_one('k0 scalar', expected(i), scalar)
    end do
    call scifort_k0_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('k0 uniform')
    do i = 1, 5
        expected(i) = k0(args(i,1))
    end do
    call scifort_k0_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('k0 elementwise')

    ! k0e
    args(:,1) = 2.3_dp
    args(:,1) = [2.3_dp, 2.3099999999999996_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = k0e(args(i,1))
        scalar = scifort_k0e_f64(args(i,1))
        call compare_one('k0e scalar', expected(i), scalar)
    end do
    call scifort_k0e_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('k0e uniform')
    do i = 1, 5
        expected(i) = k0e(args(i,1))
    end do
    call scifort_k0e_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('k0e elementwise')

    ! k1
    args(:,1) = 2.3_dp
    args(:,1) = [2.3_dp, 2.3099999999999996_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = k1(args(i,1))
        scalar = scifort_k1_f64(args(i,1))
        call compare_one('k1 scalar', expected(i), scalar)
    end do
    call scifort_k1_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('k1 uniform')
    do i = 1, 5
        expected(i) = k1(args(i,1))
    end do
    call scifort_k1_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('k1 elementwise')

    ! k1e
    args(:,1) = 2.3_dp
    args(:,1) = [2.3_dp, 2.3099999999999996_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = k1e(args(i,1))
        scalar = scifort_k1e_f64(args(i,1))
        call compare_one('k1e scalar', expected(i), scalar)
    end do
    call scifort_k1e_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('k1e uniform')
    do i = 1, 5
        expected(i) = k1e(args(i,1))
    end do
    call scifort_k1e_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('k1e elementwise')

    ! y0
    args(:,1) = 0.7_dp
    args(:,1) = [0.7_dp, 0.71_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = y0(args(i,1))
        scalar = scifort_y0_f64(args(i,1))
        call compare_one('y0 scalar', expected(i), scalar)
    end do
    call scifort_y0_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('y0 uniform')
    do i = 1, 5
        expected(i) = y0(args(i,1))
    end do
    call scifort_y0_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('y0 elementwise')

    ! y1
    args(:,1) = 0.7_dp
    args(:,1) = [0.7_dp, 0.71_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = y1(args(i,1))
        scalar = scifort_y1_f64(args(i,1))
        call compare_one('y1 scalar', expected(i), scalar)
    end do
    call scifort_y1_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('y1 uniform')
    do i = 1, 5
        expected(i) = y1(args(i,1))
    end do
    call scifort_y1_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('y1 elementwise')

    ! iv
    args(:,1) = 1.3_dp
    args(:,2) = 2.4_dp
    args(:,1) = [1.3_dp, 1.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = iv(args(i,1), args(i,2))
        scalar = scifort_iv_f64(args(i,1), 2.4_dp)
        call compare_one('iv scalar', expected(i), scalar)
    end do
    call scifort_iv_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        2.4_dp, c_loc(actual), status)
    call compare('iv uniform')
    args(2,2) = 2.4099999999999997_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = iv(args(i,1), args(i,2))
    end do
    call scifort_iv_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('iv elementwise')

    ! ive
    args(:,1) = 1.3_dp
    args(:,2) = 2.4_dp
    args(:,1) = [1.3_dp, 1.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = ive(args(i,1), args(i,2))
        scalar = scifort_ive_f64(args(i,1), 2.4_dp)
        call compare_one('ive scalar', expected(i), scalar)
    end do
    call scifort_ive_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        2.4_dp, c_loc(actual), status)
    call compare('ive uniform')
    args(2,2) = 2.4099999999999997_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = ive(args(i,1), args(i,2))
    end do
    call scifort_ive_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('ive elementwise')

    ! kn
    args(:,1) = 2.0_dp
    args(:,2) = 2.4_dp
    args(:,1) = [2.0_dp, 2.01_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        ! Fixed rows contain fractional or nonfinite integer arguments.
        if (i == 2 .or. i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = kn(int(args(i,1)), args(i,2))
        end if
        scalar = scifort_kn_f64(args(i,1), 2.4_dp)
        call compare_one('kn scalar', expected(i), scalar)
    end do
    call scifort_kn_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        2.4_dp, c_loc(actual), status)
    call compare('kn uniform')
    args(2,2) = 2.4099999999999997_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        ! Fixed rows contain fractional or nonfinite integer arguments.
        if (i == 2 .or. i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = kn(int(args(i,1)), args(i,2))
        end if
    end do
    call scifort_kn_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('kn elementwise')

    ! kv
    args(:,1) = 1.3_dp
    args(:,2) = 2.4_dp
    args(:,1) = [1.3_dp, 1.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = kv(args(i,1), args(i,2))
        scalar = scifort_kv_f64(args(i,1), 2.4_dp)
        call compare_one('kv scalar', expected(i), scalar)
    end do
    call scifort_kv_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        2.4_dp, c_loc(actual), status)
    call compare('kv uniform')
    args(2,2) = 2.4099999999999997_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = kv(args(i,1), args(i,2))
    end do
    call scifort_kv_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('kv elementwise')

    ! kve
    args(:,1) = 1.3_dp
    args(:,2) = 2.4_dp
    args(:,1) = [1.3_dp, 1.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = kve(args(i,1), args(i,2))
        scalar = scifort_kve_f64(args(i,1), 2.4_dp)
        call compare_one('kve scalar', expected(i), scalar)
    end do
    call scifort_kve_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        2.4_dp, c_loc(actual), status)
    call compare('kve uniform')
    args(2,2) = 2.4099999999999997_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = kve(args(i,1), args(i,2))
    end do
    call scifort_kve_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('kve elementwise')

    ! yn
    args(:,1) = 2.0_dp
    args(:,2) = 2.4_dp
    args(:,1) = [2.0_dp, 2.01_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        ! Fixed rows contain fractional or nonfinite integer arguments.
        if (i == 2 .or. i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = yn(int(args(i,1)), args(i,2))
        end if
        scalar = scifort_yn_f64(args(i,1), 2.4_dp)
        call compare_one('yn scalar', expected(i), scalar)
    end do
    call scifort_yn_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        2.4_dp, c_loc(actual), status)
    call compare('yn uniform')
    args(2,2) = 2.4099999999999997_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        ! Fixed rows contain fractional or nonfinite integer arguments.
        if (i == 2 .or. i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = yn(int(args(i,1)), args(i,2))
        end if
    end do
    call scifort_yn_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('yn elementwise')

    ! besseli_ratio
    args(:,1) = 1.3_dp
    args(:,2) = 2.4_dp
    args(:,1) = [1.3_dp, 1.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = besseli_ratio(args(i,1), args(i,2))
        scalar = scifort_besseli_ratio_f64(args(i,1), 2.4_dp)
        call compare_one('besseli_ratio scalar', expected(i), scalar)
    end do
    call scifort_besseli_ratio_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        2.4_dp, c_loc(actual), status)
    call compare('besseli_ratio uniform')
    args(2,2) = 2.4099999999999997_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = besseli_ratio(args(i,1), args(i,2))
    end do
    call scifort_besseli_ratio_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('besseli_ratio elementwise')

    ! log_besseli_scaled
    args(:,1) = 1.3_dp
    args(:,2) = 2.4_dp
    args(:,1) = [1.3_dp, 1.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = log_besseli_scaled(args(i,1), args(i,2))
        scalar = scifort_log_besseli_scaled_f64(args(i,1), 2.4_dp)
        call compare_one('log_besseli_scaled scalar', expected(i), scalar)
    end do
    call scifort_log_besseli_scaled_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        2.4_dp, c_loc(actual), status)
    call compare('log_besseli_scaled uniform')
    args(2,2) = 2.4099999999999997_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = log_besseli_scaled(args(i,1), args(i,2))
    end do
    call scifort_log_besseli_scaled_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('log_besseli_scaled elementwise')

    ! log_besselk
    args(:,1) = 1.3_dp
    args(:,2) = 2.4_dp
    args(:,1) = [1.3_dp, 1.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = log_besselk(args(i,1), args(i,2))
        scalar = scifort_log_besselk_f64(args(i,1), 2.4_dp)
        call compare_one('log_besselk scalar', expected(i), scalar)
    end do
    call scifort_log_besselk_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        2.4_dp, c_loc(actual), status)
    call compare('log_besselk uniform')
    args(2,2) = 2.4099999999999997_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = log_besselk(args(i,1), args(i,2))
    end do
    call scifort_log_besselk_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('log_besselk elementwise')

    ! log_besselk_scaled
    args(:,1) = 1.3_dp
    args(:,2) = 2.4_dp
    args(:,1) = [1.3_dp, 1.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = log_besselk_scaled(args(i,1), args(i,2))
        scalar = scifort_log_besselk_scaled_f64(args(i,1), 2.4_dp)
        call compare_one('log_besselk_scaled scalar', expected(i), scalar)
    end do
    call scifort_log_besselk_scaled_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        2.4_dp, c_loc(actual), status)
    call compare('log_besselk_scaled uniform')
    args(2,2) = 2.4099999999999997_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = log_besselk_scaled(args(i,1), args(i,2))
    end do
    call scifort_log_besselk_scaled_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('log_besselk_scaled elementwise')

    ! log_besselk_order_derivative
    args(:,1) = 1.3_dp
    args(:,2) = 2.4_dp
    args(:,1) = [1.3_dp, 1.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = log_besselk_order_derivative(args(i,1), args(i,2))
        scalar = scifort_log_besselk_order_derivative_f64(args(i,1), 2.4_dp)
        call compare_one('log_besselk_order_derivative scalar', expected(i), scalar)
    end do
    call scifort_log_besselk_order_derivative_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        2.4_dp, c_loc(actual), status)
    call compare('log_besselk_order_derivative uniform')
    args(2,2) = 2.4099999999999997_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = log_besselk_order_derivative(args(i,1), args(i,2))
    end do
    call scifort_log_besselk_order_derivative_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('log_besselk_order_derivative elementwise')

    ! besselk_log_derivative_x
    args(:,1) = 1.3_dp
    args(:,2) = 2.4_dp
    args(:,1) = [1.3_dp, 1.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = besselk_log_derivative_x(args(i,1), args(i,2))
        scalar = scifort_besselk_log_derivative_x_f64(args(i,1), 2.4_dp)
        call compare_one('besselk_log_derivative_x scalar', expected(i), scalar)
    end do
    call scifort_besselk_log_derivative_x_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        2.4_dp, c_loc(actual), status)
    call compare('besselk_log_derivative_x uniform')
    args(2,2) = 2.4099999999999997_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = besselk_log_derivative_x(args(i,1), args(i,2))
    end do
    call scifort_besselk_log_derivative_x_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('besselk_log_derivative_x elementwise')

    print '(a,i0)', 'bessel probability native/C values: ', cases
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
end program test_bessel_probability_special_c_api
