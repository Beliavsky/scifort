! SPDX-License-Identifier: MIT
program test_gamma_probability_special_c_api
    use, intrinsic :: iso_c_binding, only : c_size_t, c_int, c_loc
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite, &
        ieee_value, ieee_quiet_nan, ieee_positive_inf
    use scifort_kinds, only : dp
    use scifort_gamma_family, only : &
        gamma, &
        gammasgn, &
        loggamma, &
        multigammaln, &
        rgamma
    use scifort_gamma_combinatorics, only : &
        beta, &
        binom, &
        poch, &
        polygamma
    use scifort_factorials, only : &
        comb, &
        factorial, &
        factorial2, &
        factorialk, &
        perm
    use scifort_hypergeometric, only : &
        hyp0f1, &
        hyp1f1, &
        hyp2f1, &
        hyperu
    use scifort_owens_t, only : &
        owens_t
    use scifort_c_api_generated_distribution_special
    implicit none
    real(dp), target :: args(5,4), actual(5)
    real(dp) :: expected(5), scalar, nan, pinf
    integer(c_int) :: status
    integer :: i, cases

    nan = ieee_value(1.0_dp, ieee_quiet_nan)
    pinf = ieee_value(1.0_dp, ieee_positive_inf)
    cases = 0

    ! gamma
    args(:,1) = 2.5_dp
    args(:,1) = [2.5_dp, 2.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = gamma(args(i,1))
        scalar = scifort_gamma_f64(args(i,1))
        call compare_one('gamma scalar', expected(i), scalar)
    end do
    call scifort_gamma_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('gamma uniform')
    do i = 1, 5
        expected(i) = gamma(args(i,1))
    end do
    call scifort_gamma_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('gamma elementwise')

    ! gammasgn
    args(:,1) = -0.4_dp
    args(:,1) = [-0.4_dp, -0.39_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = gammasgn(args(i,1))
        scalar = scifort_gammasgn_f64(args(i,1))
        call compare_one('gammasgn scalar', expected(i), scalar)
    end do
    call scifort_gammasgn_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('gammasgn uniform')
    do i = 1, 5
        expected(i) = gammasgn(args(i,1))
    end do
    call scifort_gammasgn_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('gammasgn elementwise')

    ! loggamma
    args(:,1) = 2.5_dp
    args(:,1) = [2.5_dp, 2.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = loggamma(args(i,1))
        scalar = scifort_loggamma_f64(args(i,1))
        call compare_one('loggamma scalar', expected(i), scalar)
    end do
    call scifort_loggamma_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('loggamma uniform')
    do i = 1, 5
        expected(i) = loggamma(args(i,1))
    end do
    call scifort_loggamma_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('loggamma elementwise')

    ! multigammaln
    args(:,1) = 3.5_dp
    args(:,2) = 3.0_dp
    args(:,1) = [3.5_dp, 3.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = multigammaln(args(i,1), int(args(i,2)))
        scalar = scifort_multigammaln_f64(args(i,1), 3.0_dp)
        call compare_one('multigammaln scalar', expected(i), scalar)
    end do
    call scifort_multigammaln_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        3.0_dp, c_loc(actual), status)
    call compare('multigammaln uniform')
    args(2,2) = 3.01_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        ! Fixed rows contain fractional or nonfinite integer arguments.
        if (i == 2 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = multigammaln(args(i,1), int(args(i,2)))
        end if
    end do
    call scifort_multigammaln_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('multigammaln elementwise')

    ! rgamma
    args(:,1) = 2.5_dp
    args(:,1) = [2.5_dp, 2.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = rgamma(args(i,1))
        scalar = scifort_rgamma_f64(args(i,1))
        call compare_one('rgamma scalar', expected(i), scalar)
    end do
    call scifort_rgamma_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('rgamma uniform')
    do i = 1, 5
        expected(i) = rgamma(args(i,1))
    end do
    call scifort_rgamma_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('rgamma elementwise')

    ! beta
    args(:,1) = 2.5_dp
    args(:,2) = 3.5_dp
    args(:,1) = [2.5_dp, 2.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = beta(args(i,1), args(i,2))
        scalar = scifort_beta_f64(args(i,1), 3.5_dp)
        call compare_one('beta scalar', expected(i), scalar)
    end do
    call scifort_beta_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        3.5_dp, c_loc(actual), status)
    call compare('beta uniform')
    args(2,2) = 3.51_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = beta(args(i,1), args(i,2))
    end do
    call scifort_beta_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('beta elementwise')

    ! binom
    args(:,1) = 5.5_dp
    args(:,2) = 2.1_dp
    args(:,1) = [5.5_dp, 5.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = binom(args(i,1), args(i,2))
        scalar = scifort_binom_f64(args(i,1), 2.1_dp)
        call compare_one('binom scalar', expected(i), scalar)
    end do
    call scifort_binom_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        2.1_dp, c_loc(actual), status)
    call compare('binom uniform')
    args(2,2) = 2.11_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = binom(args(i,1), args(i,2))
    end do
    call scifort_binom_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('binom elementwise')

    ! poch
    args(:,1) = 2.5_dp
    args(:,2) = 1.2_dp
    args(:,1) = [2.5_dp, 2.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = poch(args(i,1), args(i,2))
        scalar = scifort_poch_f64(args(i,1), 1.2_dp)
        call compare_one('poch scalar', expected(i), scalar)
    end do
    call scifort_poch_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        1.2_dp, c_loc(actual), status)
    call compare('poch uniform')
    args(2,2) = 1.21_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = poch(args(i,1), args(i,2))
    end do
    call scifort_poch_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('poch elementwise')

    ! polygamma
    args(:,1) = 2.0_dp
    args(:,2) = 1.3_dp
    args(:,1) = [2.0_dp, 2.01_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        ! Fixed rows contain fractional or nonfinite integer arguments.
        if (i == 2 .or. i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = polygamma(int(args(i,1)), args(i,2))
        end if
        scalar = scifort_polygamma_f64(args(i,1), 1.3_dp)
        call compare_one('polygamma scalar', expected(i), scalar)
    end do
    call scifort_polygamma_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        1.3_dp, c_loc(actual), status)
    call compare('polygamma uniform')
    args(2,2) = 1.31_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        ! Fixed rows contain fractional or nonfinite integer arguments.
        if (i == 2 .or. i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = polygamma(int(args(i,1)), args(i,2))
        end if
    end do
    call scifort_polygamma_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('polygamma elementwise')

    ! comb
    args(:,1) = 6.0_dp
    args(:,2) = 2.0_dp
    args(:,1) = [6.0_dp, 6.01_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = comb(args(i,1), args(i,2))
        scalar = scifort_comb_f64(args(i,1), 2.0_dp)
        call compare_one('comb scalar', expected(i), scalar)
    end do
    call scifort_comb_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        2.0_dp, c_loc(actual), status)
    call compare('comb uniform')
    args(2,2) = 2.01_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = comb(args(i,1), args(i,2))
    end do
    call scifort_comb_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('comb elementwise')

    ! factorial
    args(:,1) = 5.5_dp
    args(:,1) = [5.5_dp, 5.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = factorial(args(i,1))
        scalar = scifort_factorial_f64(args(i,1))
        call compare_one('factorial scalar', expected(i), scalar)
    end do
    call scifort_factorial_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('factorial uniform')
    do i = 1, 5
        expected(i) = factorial(args(i,1))
    end do
    call scifort_factorial_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('factorial elementwise')

    ! factorial2
    args(:,1) = 8.0_dp
    args(:,1) = [8.0_dp, 8.01_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        ! Fixed rows contain fractional or nonfinite integer arguments.
        if (i == 2 .or. i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = factorial2(int(args(i,1)))
        end if
        scalar = scifort_factorial2_f64(args(i,1))
        call compare_one('factorial2 scalar', expected(i), scalar)
    end do
    call scifort_factorial2_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('factorial2 uniform')
    do i = 1, 5
        ! Fixed rows contain fractional or nonfinite integer arguments.
        if (i == 2 .or. i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = factorial2(int(args(i,1)))
        end if
    end do
    call scifort_factorial2_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('factorial2 elementwise')

    ! factorialk
    args(:,1) = 8.0_dp
    args(:,2) = 3.0_dp
    args(:,1) = [8.0_dp, 8.01_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        ! Fixed rows contain fractional or nonfinite integer arguments.
        if (i == 2 .or. i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = factorialk(int(args(i,1)), int(args(i,2)))
        end if
        scalar = scifort_factorialk_f64(args(i,1), 3.0_dp)
        call compare_one('factorialk scalar', expected(i), scalar)
    end do
    call scifort_factorialk_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        3.0_dp, c_loc(actual), status)
    call compare('factorialk uniform')
    args(2,2) = 3.01_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        ! Fixed rows contain fractional or nonfinite integer arguments.
        if (i == 2 .or. i == 4 .or. i == 5) then
            expected(i) = nan
        else
            expected(i) = factorialk(int(args(i,1)), int(args(i,2)))
        end if
    end do
    call scifort_factorialk_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('factorialk elementwise')

    ! perm
    args(:,1) = 6.0_dp
    args(:,2) = 2.0_dp
    args(:,1) = [6.0_dp, 6.01_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = perm(args(i,1), args(i,2))
        scalar = scifort_perm_f64(args(i,1), 2.0_dp)
        call compare_one('perm scalar', expected(i), scalar)
    end do
    call scifort_perm_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        2.0_dp, c_loc(actual), status)
    call compare('perm uniform')
    args(2,2) = 2.01_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = perm(args(i,1), args(i,2))
    end do
    call scifort_perm_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('perm elementwise')

    ! hyp0f1
    args(:,1) = 2.5_dp
    args(:,2) = 0.4_dp
    args(:,1) = [2.5_dp, 2.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = hyp0f1(args(i,1), args(i,2))
        scalar = scifort_hyp0f1_f64(args(i,1), 0.4_dp)
        call compare_one('hyp0f1 scalar', expected(i), scalar)
    end do
    call scifort_hyp0f1_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.4_dp, c_loc(actual), status)
    call compare('hyp0f1 uniform')
    args(2,2) = 0.41000000000000003_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = hyp0f1(args(i,1), args(i,2))
    end do
    call scifort_hyp0f1_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('hyp0f1 elementwise')

    ! hyp1f1
    args(:,1) = 1.2_dp
    args(:,2) = 2.3_dp
    args(:,3) = 0.4_dp
    args(:,1) = [1.2_dp, 1.21_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = hyp1f1(args(i,1), args(i,2), args(i,3))
        scalar = scifort_hyp1f1_f64(args(i,1), 2.3_dp, 0.4_dp)
        call compare_one('hyp1f1 scalar', expected(i), scalar)
    end do
    call scifort_hyp1f1_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        2.3_dp, 0.4_dp, c_loc(actual), status)
    call compare('hyp1f1 uniform')
    args(2,2) = 2.3099999999999996_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = hyp1f1(args(i,1), args(i,2), args(i,3))
    end do
    call scifort_hyp1f1_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('hyp1f1 elementwise')

    ! hyp2f1
    args(:,1) = 1.2_dp
    args(:,2) = 0.7_dp
    args(:,3) = 2.3_dp
    args(:,4) = 0.2_dp
    args(:,1) = [1.2_dp, 1.21_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = hyp2f1(args(i,1), args(i,2), args(i,3), args(i,4))
        scalar = scifort_hyp2f1_f64(args(i,1), 0.7_dp, 2.3_dp, 0.2_dp)
        call compare_one('hyp2f1 scalar', expected(i), scalar)
    end do
    call scifort_hyp2f1_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.7_dp, 2.3_dp, 0.2_dp, c_loc(actual), status)
    call compare('hyp2f1 uniform')
    args(2,2) = 0.71_dp
    args(3,4) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = hyp2f1(args(i,1), args(i,2), args(i,3), args(i,4))
    end do
    call scifort_hyp2f1_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), args(:,4), actual, status)
    call compare('hyp2f1 elementwise')

    ! hyperu
    args(:,1) = 2.3_dp
    args(:,2) = 1.7_dp
    args(:,3) = 4.2_dp
    args(:,1) = [2.3_dp, 2.3099999999999996_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = hyperu(args(i,1), args(i,2), args(i,3))
        scalar = scifort_hyperu_f64(args(i,1), 1.7_dp, 4.2_dp)
        call compare_one('hyperu scalar', expected(i), scalar)
    end do
    call scifort_hyperu_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        1.7_dp, 4.2_dp, c_loc(actual), status)
    call compare('hyperu uniform')
    args(2,2) = 1.71_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = hyperu(args(i,1), args(i,2), args(i,3))
    end do
    call scifort_hyperu_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('hyperu elementwise')

    ! owens_t
    args(:,1) = 0.7_dp
    args(:,2) = 0.3_dp
    args(:,1) = [0.7_dp, 0.71_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = owens_t(args(i,1), args(i,2))
        scalar = scifort_owens_t_f64(args(i,1), 0.3_dp)
        call compare_one('owens_t scalar', expected(i), scalar)
    end do
    call scifort_owens_t_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.3_dp, c_loc(actual), status)
    call compare('owens_t uniform')
    args(2,2) = 0.31_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = owens_t(args(i,1), args(i,2))
    end do
    call scifort_owens_t_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('owens_t elementwise')

    print '(a,i0)', 'gamma probability native/C values: ', cases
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
end program test_gamma_probability_special_c_api
