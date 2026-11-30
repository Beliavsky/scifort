! SPDX-License-Identifier: MIT
program test_core_probability_special_c_api
    use, intrinsic :: iso_c_binding, only : c_size_t, c_int, c_loc
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, &
        ieee_quiet_nan, ieee_positive_inf
    use scifort_kinds, only : dp
    use scifort_incomplete_beta, only : &
        betainc, &
        betaincc, &
        betaincinv, &
        betainccinv
    use scifort_incomplete_gamma, only : &
        gammainc, &
        gammaincc, &
        gammaincinv, &
        gammainccinv, &
        log_gammainc, &
        log_gammaincc
    use scifort_special_elementary, only : &
        betaln, &
        gammaln, &
        digamma, &
        psi, &
        ndtr, &
        ndtri, &
        log_ndtr, &
        ndtri_exp, &
        expit, &
        logit, &
        log_expit, &
        entr, &
        rel_entr, &
        kl_div
    use scifort_c_api_generated_distribution_special
    implicit none
    real(dp), target :: args(5,3), actual(5)
    real(dp) :: expected(5), scalar, nan, pinf
    integer(c_int) :: status
    integer :: i, cases

    nan = ieee_value(1.0_dp, ieee_quiet_nan)
    pinf = ieee_value(1.0_dp, ieee_positive_inf)
    cases = 0

    ! betainc
    args(:,1) = 2.5_dp
    args(:,2) = 3.5_dp
    args(:,3) = 0.4_dp
    args(:,1) = [2.5_dp, 2.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = betainc(args(i,1), args(i,2), args(i,3))
        scalar = scifort_betainc_f64(args(i,1), 3.5_dp, 0.4_dp)
        call compare_one('betainc scalar', expected(i), scalar)
    end do
    call scifort_betainc_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        3.5_dp, 0.4_dp, c_loc(actual), status)
    call compare('betainc uniform')
    args(2,2) = 3.51_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = betainc(args(i,1), args(i,2), args(i,3))
    end do
    call scifort_betainc_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('betainc elementwise')

    ! betaincc
    args(:,1) = 2.5_dp
    args(:,2) = 3.5_dp
    args(:,3) = 0.4_dp
    args(:,1) = [2.5_dp, 2.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = betaincc(args(i,1), args(i,2), args(i,3))
        scalar = scifort_betaincc_f64(args(i,1), 3.5_dp, 0.4_dp)
        call compare_one('betaincc scalar', expected(i), scalar)
    end do
    call scifort_betaincc_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        3.5_dp, 0.4_dp, c_loc(actual), status)
    call compare('betaincc uniform')
    args(2,2) = 3.51_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = betaincc(args(i,1), args(i,2), args(i,3))
    end do
    call scifort_betaincc_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('betaincc elementwise')

    ! betaincinv
    args(:,1) = 2.5_dp
    args(:,2) = 3.5_dp
    args(:,3) = 0.3_dp
    args(:,1) = [2.5_dp, 2.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = betaincinv(args(i,1), args(i,2), args(i,3))
        scalar = scifort_betaincinv_f64(args(i,1), 3.5_dp, 0.3_dp)
        call compare_one('betaincinv scalar', expected(i), scalar)
    end do
    call scifort_betaincinv_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        3.5_dp, 0.3_dp, c_loc(actual), status)
    call compare('betaincinv uniform')
    args(2,2) = 3.51_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = betaincinv(args(i,1), args(i,2), args(i,3))
    end do
    call scifort_betaincinv_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('betaincinv elementwise')

    ! betainccinv
    args(:,1) = 2.5_dp
    args(:,2) = 3.5_dp
    args(:,3) = 0.3_dp
    args(:,1) = [2.5_dp, 2.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = betainccinv(args(i,1), args(i,2), args(i,3))
        scalar = scifort_betainccinv_f64(args(i,1), 3.5_dp, 0.3_dp)
        call compare_one('betainccinv scalar', expected(i), scalar)
    end do
    call scifort_betainccinv_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        3.5_dp, 0.3_dp, c_loc(actual), status)
    call compare('betainccinv uniform')
    args(2,2) = 3.51_dp
    args(3,3) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = betainccinv(args(i,1), args(i,2), args(i,3))
    end do
    call scifort_betainccinv_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), args(:,3), actual, status)
    call compare('betainccinv elementwise')

    ! gammainc
    args(:,1) = 2.5_dp
    args(:,2) = 3.0_dp
    args(:,1) = [2.5_dp, 2.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = gammainc(args(i,1), args(i,2))
        scalar = scifort_gammainc_f64(args(i,1), 3.0_dp)
        call compare_one('gammainc scalar', expected(i), scalar)
    end do
    call scifort_gammainc_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        3.0_dp, c_loc(actual), status)
    call compare('gammainc uniform')
    args(2,2) = 3.01_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = gammainc(args(i,1), args(i,2))
    end do
    call scifort_gammainc_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('gammainc elementwise')

    ! gammaincc
    args(:,1) = 2.5_dp
    args(:,2) = 3.0_dp
    args(:,1) = [2.5_dp, 2.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = gammaincc(args(i,1), args(i,2))
        scalar = scifort_gammaincc_f64(args(i,1), 3.0_dp)
        call compare_one('gammaincc scalar', expected(i), scalar)
    end do
    call scifort_gammaincc_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        3.0_dp, c_loc(actual), status)
    call compare('gammaincc uniform')
    args(2,2) = 3.01_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = gammaincc(args(i,1), args(i,2))
    end do
    call scifort_gammaincc_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('gammaincc elementwise')

    ! gammaincinv
    args(:,1) = 2.5_dp
    args(:,2) = 0.3_dp
    args(:,1) = [2.5_dp, 2.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = gammaincinv(args(i,1), args(i,2))
        scalar = scifort_gammaincinv_f64(args(i,1), 0.3_dp)
        call compare_one('gammaincinv scalar', expected(i), scalar)
    end do
    call scifort_gammaincinv_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.3_dp, c_loc(actual), status)
    call compare('gammaincinv uniform')
    args(2,2) = 0.31_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = gammaincinv(args(i,1), args(i,2))
    end do
    call scifort_gammaincinv_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('gammaincinv elementwise')

    ! gammainccinv
    args(:,1) = 2.5_dp
    args(:,2) = 0.3_dp
    args(:,1) = [2.5_dp, 2.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = gammainccinv(args(i,1), args(i,2))
        scalar = scifort_gammainccinv_f64(args(i,1), 0.3_dp)
        call compare_one('gammainccinv scalar', expected(i), scalar)
    end do
    call scifort_gammainccinv_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.3_dp, c_loc(actual), status)
    call compare('gammainccinv uniform')
    args(2,2) = 0.31_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = gammainccinv(args(i,1), args(i,2))
    end do
    call scifort_gammainccinv_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('gammainccinv elementwise')

    ! log_gammainc
    args(:,1) = 2.5_dp
    args(:,2) = 3.0_dp
    args(:,1) = [2.5_dp, 2.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = log_gammainc(args(i,1), args(i,2))
        scalar = scifort_log_gammainc_f64(args(i,1), 3.0_dp)
        call compare_one('log_gammainc scalar', expected(i), scalar)
    end do
    call scifort_log_gammainc_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        3.0_dp, c_loc(actual), status)
    call compare('log_gammainc uniform')
    args(2,2) = 3.01_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = log_gammainc(args(i,1), args(i,2))
    end do
    call scifort_log_gammainc_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('log_gammainc elementwise')

    ! log_gammaincc
    args(:,1) = 2.5_dp
    args(:,2) = 3.0_dp
    args(:,1) = [2.5_dp, 2.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = log_gammaincc(args(i,1), args(i,2))
        scalar = scifort_log_gammaincc_f64(args(i,1), 3.0_dp)
        call compare_one('log_gammaincc scalar', expected(i), scalar)
    end do
    call scifort_log_gammaincc_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        3.0_dp, c_loc(actual), status)
    call compare('log_gammaincc uniform')
    args(2,2) = 3.01_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = log_gammaincc(args(i,1), args(i,2))
    end do
    call scifort_log_gammaincc_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('log_gammaincc elementwise')

    ! betaln
    args(:,1) = 2.5_dp
    args(:,2) = 3.5_dp
    args(:,1) = [2.5_dp, 2.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = betaln(args(i,1), args(i,2))
        scalar = scifort_betaln_f64(args(i,1), 3.5_dp)
        call compare_one('betaln scalar', expected(i), scalar)
    end do
    call scifort_betaln_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        3.5_dp, c_loc(actual), status)
    call compare('betaln uniform')
    args(2,2) = 3.51_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = betaln(args(i,1), args(i,2))
    end do
    call scifort_betaln_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('betaln elementwise')

    ! gammaln
    args(:,1) = 2.5_dp
    args(:,1) = [2.5_dp, 2.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = gammaln(args(i,1))
        scalar = scifort_gammaln_f64(args(i,1))
        call compare_one('gammaln scalar', expected(i), scalar)
    end do
    call scifort_gammaln_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('gammaln uniform')
    do i = 1, 5
        expected(i) = gammaln(args(i,1))
    end do
    call scifort_gammaln_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('gammaln elementwise')

    ! digamma
    args(:,1) = 2.5_dp
    args(:,1) = [2.5_dp, 2.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = digamma(args(i,1))
        scalar = scifort_digamma_f64(args(i,1))
        call compare_one('digamma scalar', expected(i), scalar)
    end do
    call scifort_digamma_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('digamma uniform')
    do i = 1, 5
        expected(i) = digamma(args(i,1))
    end do
    call scifort_digamma_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('digamma elementwise')

    ! psi
    args(:,1) = 2.5_dp
    args(:,1) = [2.5_dp, 2.51_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = psi(args(i,1))
        scalar = scifort_psi_f64(args(i,1))
        call compare_one('psi scalar', expected(i), scalar)
    end do
    call scifort_psi_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('psi uniform')
    do i = 1, 5
        expected(i) = psi(args(i,1))
    end do
    call scifort_psi_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('psi elementwise')

    ! ndtr
    args(:,1) = 0.3_dp
    args(:,1) = [0.3_dp, 0.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = ndtr(args(i,1))
        scalar = scifort_ndtr_f64(args(i,1))
        call compare_one('ndtr scalar', expected(i), scalar)
    end do
    call scifort_ndtr_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('ndtr uniform')
    do i = 1, 5
        expected(i) = ndtr(args(i,1))
    end do
    call scifort_ndtr_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('ndtr elementwise')

    ! ndtri
    args(:,1) = 0.3_dp
    args(:,1) = [0.3_dp, 0.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = ndtri(args(i,1))
        scalar = scifort_ndtri_f64(args(i,1))
        call compare_one('ndtri scalar', expected(i), scalar)
    end do
    call scifort_ndtri_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('ndtri uniform')
    do i = 1, 5
        expected(i) = ndtri(args(i,1))
    end do
    call scifort_ndtri_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('ndtri elementwise')

    ! log_ndtr
    args(:,1) = -3.0_dp
    args(:,1) = [-3.0_dp, -2.99_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = log_ndtr(args(i,1))
        scalar = scifort_log_ndtr_f64(args(i,1))
        call compare_one('log_ndtr scalar', expected(i), scalar)
    end do
    call scifort_log_ndtr_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('log_ndtr uniform')
    do i = 1, 5
        expected(i) = log_ndtr(args(i,1))
    end do
    call scifort_log_ndtr_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('log_ndtr elementwise')

    ! ndtri_exp
    args(:,1) = -3.0_dp
    args(:,1) = [-3.0_dp, -2.99_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = ndtri_exp(args(i,1))
        scalar = scifort_ndtri_exp_f64(args(i,1))
        call compare_one('ndtri_exp scalar', expected(i), scalar)
    end do
    call scifort_ndtri_exp_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('ndtri_exp uniform')
    do i = 1, 5
        expected(i) = ndtri_exp(args(i,1))
    end do
    call scifort_ndtri_exp_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('ndtri_exp elementwise')

    ! expit
    args(:,1) = 0.3_dp
    args(:,1) = [0.3_dp, 0.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = expit(args(i,1))
        scalar = scifort_expit_f64(args(i,1))
        call compare_one('expit scalar', expected(i), scalar)
    end do
    call scifort_expit_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('expit uniform')
    do i = 1, 5
        expected(i) = expit(args(i,1))
    end do
    call scifort_expit_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('expit elementwise')

    ! logit
    args(:,1) = 0.3_dp
    args(:,1) = [0.3_dp, 0.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = logit(args(i,1))
        scalar = scifort_logit_f64(args(i,1))
        call compare_one('logit scalar', expected(i), scalar)
    end do
    call scifort_logit_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('logit uniform')
    do i = 1, 5
        expected(i) = logit(args(i,1))
    end do
    call scifort_logit_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('logit elementwise')

    ! log_expit
    args(:,1) = -3.0_dp
    args(:,1) = [-3.0_dp, -2.99_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = log_expit(args(i,1))
        scalar = scifort_log_expit_f64(args(i,1))
        call compare_one('log_expit scalar', expected(i), scalar)
    end do
    call scifort_log_expit_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('log_expit uniform')
    do i = 1, 5
        expected(i) = log_expit(args(i,1))
    end do
    call scifort_log_expit_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('log_expit elementwise')

    ! entr
    args(:,1) = 0.3_dp
    args(:,1) = [0.3_dp, 0.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = entr(args(i,1))
        scalar = scifort_entr_f64(args(i,1))
        call compare_one('entr scalar', expected(i), scalar)
    end do
    call scifort_entr_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        c_loc(actual), status)
    call compare('entr uniform')
    do i = 1, 5
        expected(i) = entr(args(i,1))
    end do
    call scifort_entr_elementwise_f64(5_c_size_t, &
        args(:,1), actual, status)
    call compare('entr elementwise')

    ! rel_entr
    args(:,1) = 0.3_dp
    args(:,2) = 0.7_dp
    args(:,1) = [0.3_dp, 0.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = rel_entr(args(i,1), args(i,2))
        scalar = scifort_rel_entr_f64(args(i,1), 0.7_dp)
        call compare_one('rel_entr scalar', expected(i), scalar)
    end do
    call scifort_rel_entr_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.7_dp, c_loc(actual), status)
    call compare('rel_entr uniform')
    args(2,2) = 0.71_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = rel_entr(args(i,1), args(i,2))
    end do
    call scifort_rel_entr_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('rel_entr elementwise')

    ! kl_div
    args(:,1) = 0.3_dp
    args(:,2) = 0.7_dp
    args(:,1) = [0.3_dp, 0.31_dp, 0.0_dp, nan, pinf]
    do i = 1, 5
        expected(i) = kl_div(args(i,1), args(i,2))
        scalar = scifort_kl_div_f64(args(i,1), 0.7_dp)
        call compare_one('kl_div scalar', expected(i), scalar)
    end do
    call scifort_kl_div_vec_f64(5_c_size_t, c_loc(args(:,1)), &
        0.7_dp, c_loc(actual), status)
    call compare('kl_div uniform')
    args(2,2) = 0.71_dp
    args(3,2) = -1.0_dp
    args(5,2) = nan
    do i = 1, 5
        expected(i) = kl_div(args(i,1), args(i,2))
    end do
    call scifort_kl_div_elementwise_f64(5_c_size_t, &
        args(:,1), args(:,2), actual, status)
    call compare('kl_div elementwise')

    print '(a,i0)', 'core probability special native/C values: ', cases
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
end program test_core_probability_special_c_api
