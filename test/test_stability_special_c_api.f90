! SPDX-License-Identifier: MIT
program test_stability_special_c_api
    use, intrinsic :: iso_c_binding, only : c_size_t, c_int, c_loc
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, &
        ieee_quiet_nan, ieee_positive_inf
    use scifort_kinds, only : dp
    use scifort_special_elementary, only : &
        erf, &
        erfc, &
        erfinv, &
        erfcinv, &
        i0e, &
        i1e, &
        expm1, &
        log1p, &
        exprel, &
        powm1, &
        softplus, &
        xlogy, &
        xlog1py, &
        boxcox, &
        boxcox1p, &
        inv_boxcox, &
        inv_boxcox1p
    use scifort_c_api_generated_distribution_special
    implicit none
    real(dp), target :: args(5,3), actual(5)
    real(dp) :: expected(5), scalar, nan, pinf
    integer(c_int) :: status
    integer :: i, cases

    nan = ieee_value(1.0_dp, ieee_quiet_nan)
    pinf = ieee_value(1.0_dp, ieee_positive_inf)
    cases = 0

    ! erf
    args(:,1) = 0.3_dp
    args(:,1) = [0.3_dp, 0.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = erf(args(i,1))
        scalar = scifort_erf_f64(args(i,1))
        call compare_one('erf scalar', expected(i), scalar)
    end do
    call scifort_erf_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('erf uniform')
    do i = 1, 5
        expected(i) = erf(args(i,1))
    end do
    call scifort_erf_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('erf elementwise')

    ! erfc
    args(:,1) = 0.3_dp
    args(:,1) = [0.3_dp, 0.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = erfc(args(i,1))
        scalar = scifort_erfc_f64(args(i,1))
        call compare_one('erfc scalar', expected(i), scalar)
    end do
    call scifort_erfc_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('erfc uniform')
    do i = 1, 5
        expected(i) = erfc(args(i,1))
    end do
    call scifort_erfc_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('erfc elementwise')

    ! erfinv
    args(:,1) = 0.3_dp
    args(:,1) = [0.3_dp, 0.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = erfinv(args(i,1))
        scalar = scifort_erfinv_f64(args(i,1))
        call compare_one('erfinv scalar', expected(i), scalar)
    end do
    call scifort_erfinv_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('erfinv uniform')
    do i = 1, 5
        expected(i) = erfinv(args(i,1))
    end do
    call scifort_erfinv_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('erfinv elementwise')

    ! erfcinv
    args(:,1) = 0.3_dp
    args(:,1) = [0.3_dp, 0.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = erfcinv(args(i,1))
        scalar = scifort_erfcinv_f64(args(i,1))
        call compare_one('erfcinv scalar', expected(i), scalar)
    end do
    call scifort_erfcinv_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('erfcinv uniform')
    do i = 1, 5
        expected(i) = erfcinv(args(i,1))
    end do
    call scifort_erfcinv_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('erfcinv elementwise')

    ! i0e
    args(:,1) = 3.0_dp
    args(:,1) = [3.0_dp, 3.01_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = i0e(args(i,1))
        scalar = scifort_i0e_f64(args(i,1))
        call compare_one('i0e scalar', expected(i), scalar)
    end do
    call scifort_i0e_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('i0e uniform')
    do i = 1, 5
        expected(i) = i0e(args(i,1))
    end do
    call scifort_i0e_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('i0e elementwise')

    ! i1e
    args(:,1) = 3.0_dp
    args(:,1) = [3.0_dp, 3.01_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = i1e(args(i,1))
        scalar = scifort_i1e_f64(args(i,1))
        call compare_one('i1e scalar', expected(i), scalar)
    end do
    call scifort_i1e_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('i1e uniform')
    do i = 1, 5
        expected(i) = i1e(args(i,1))
    end do
    call scifort_i1e_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('i1e elementwise')

    ! expm1
    args(:,1) = 0.3_dp
    args(:,1) = [0.3_dp, 0.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = expm1(args(i,1))
        scalar = scifort_expm1_f64(args(i,1))
        call compare_one('expm1 scalar', expected(i), scalar)
    end do
    call scifort_expm1_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('expm1 uniform')
    do i = 1, 5
        expected(i) = expm1(args(i,1))
    end do
    call scifort_expm1_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('expm1 elementwise')

    ! log1p
    args(:,1) = 0.3_dp
    args(:,1) = [0.3_dp, 0.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = log1p(args(i,1))
        scalar = scifort_log1p_f64(args(i,1))
        call compare_one('log1p scalar', expected(i), scalar)
    end do
    call scifort_log1p_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('log1p uniform')
    do i = 1, 5
        expected(i) = log1p(args(i,1))
    end do
    call scifort_log1p_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('log1p elementwise')

    ! exprel
    args(:,1) = 0.3_dp
    args(:,1) = [0.3_dp, 0.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = exprel(args(i,1))
        scalar = scifort_exprel_f64(args(i,1))
        call compare_one('exprel scalar', expected(i), scalar)
    end do
    call scifort_exprel_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('exprel uniform')
    do i = 1, 5
        expected(i) = exprel(args(i,1))
    end do
    call scifort_exprel_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('exprel elementwise')

    ! powm1
    args(:,1) = 1.2_dp
    args(:,2) = 0.3_dp
    args(:,1) = [1.2_dp, 1.21_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = powm1(args(i,1), args(i,2))
        scalar = scifort_powm1_f64(args(i,1), 0.3_dp)
        call compare_one('powm1 scalar', expected(i), scalar)
    end do
    call scifort_powm1_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.3_dp, c_loc(actual), status)
    call compare('powm1 uniform')
    args(2,2) = 0.31_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = powm1(args(i,1), args(i,2))
    end do
    call scifort_powm1_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('powm1 elementwise')

    ! softplus
    args(:,1) = 0.3_dp
    args(:,1) = [0.3_dp, 0.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = softplus(args(i,1))
        scalar = scifort_softplus_f64(args(i,1))
        call compare_one('softplus scalar', expected(i), scalar)
    end do
    call scifort_softplus_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('softplus uniform')
    do i = 1, 5
        expected(i) = softplus(args(i,1))
    end do
    call scifort_softplus_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('softplus elementwise')

    ! xlogy
    args(:,1) = 0.3_dp
    args(:,2) = 0.7_dp
    args(:,1) = [0.3_dp, 0.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = xlogy(args(i,1), args(i,2))
        scalar = scifort_xlogy_f64(args(i,1), 0.7_dp)
        call compare_one('xlogy scalar', expected(i), scalar)
    end do
    call scifort_xlogy_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.7_dp, c_loc(actual), status)
    call compare('xlogy uniform')
    args(2,2) = 0.71_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = xlogy(args(i,1), args(i,2))
    end do
    call scifort_xlogy_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('xlogy elementwise')

    ! xlog1py
    args(:,1) = 0.3_dp
    args(:,2) = 0.7_dp
    args(:,1) = [0.3_dp, 0.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = xlog1py(args(i,1), args(i,2))
        scalar = scifort_xlog1py_f64(args(i,1), 0.7_dp)
        call compare_one('xlog1py scalar', expected(i), scalar)
    end do
    call scifort_xlog1py_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.7_dp, c_loc(actual), status)
    call compare('xlog1py uniform')
    args(2,2) = 0.71_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = xlog1py(args(i,1), args(i,2))
    end do
    call scifort_xlog1py_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('xlog1py elementwise')

    ! boxcox
    args(:,1) = 1.2_dp
    args(:,2) = 0.3_dp
    args(:,1) = [1.2_dp, 1.21_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = boxcox(args(i,1), args(i,2))
        scalar = scifort_boxcox_f64(args(i,1), 0.3_dp)
        call compare_one('boxcox scalar', expected(i), scalar)
    end do
    call scifort_boxcox_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.3_dp, c_loc(actual), status)
    call compare('boxcox uniform')
    args(2,2) = 0.31_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = boxcox(args(i,1), args(i,2))
    end do
    call scifort_boxcox_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('boxcox elementwise')

    ! boxcox1p
    args(:,1) = 0.2_dp
    args(:,2) = 0.3_dp
    args(:,1) = [0.2_dp, 0.21000000000000002_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = boxcox1p(args(i,1), args(i,2))
        scalar = scifort_boxcox1p_f64(args(i,1), 0.3_dp)
        call compare_one('boxcox1p scalar', expected(i), scalar)
    end do
    call scifort_boxcox1p_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.3_dp, c_loc(actual), status)
    call compare('boxcox1p uniform')
    args(2,2) = 0.31_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = boxcox1p(args(i,1), args(i,2))
    end do
    call scifort_boxcox1p_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('boxcox1p elementwise')

    ! inv_boxcox
    args(:,1) = 0.2_dp
    args(:,2) = 0.3_dp
    args(:,1) = [0.2_dp, 0.21000000000000002_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = inv_boxcox(args(i,1), args(i,2))
        scalar = scifort_inv_boxcox_f64(args(i,1), 0.3_dp)
        call compare_one('inv_boxcox scalar', expected(i), scalar)
    end do
    call scifort_inv_boxcox_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.3_dp, c_loc(actual), status)
    call compare('inv_boxcox uniform')
    args(2,2) = 0.31_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = inv_boxcox(args(i,1), args(i,2))
    end do
    call scifort_inv_boxcox_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('inv_boxcox elementwise')

    ! inv_boxcox1p
    args(:,1) = 0.2_dp
    args(:,2) = 0.3_dp
    args(:,1) = [0.2_dp, 0.21000000000000002_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = inv_boxcox1p(args(i,1), args(i,2))
        scalar = scifort_inv_boxcox1p_f64(args(i,1), 0.3_dp)
        call compare_one('inv_boxcox1p scalar', expected(i), scalar)
    end do
    call scifort_inv_boxcox1p_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.3_dp, c_loc(actual), status)
    call compare('inv_boxcox1p uniform')
    args(2,2) = 0.31_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = inv_boxcox1p(args(i,1), args(i,2))
    end do
    call scifort_inv_boxcox1p_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('inv_boxcox1p elementwise')

    print '(a,i0)', 'stability special native/C values: ', cases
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
end program test_stability_special_c_api
