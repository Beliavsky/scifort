! SPDX-License-Identifier: MIT
program test_elementary_statistical_c_api
    use, intrinsic :: iso_c_binding, only : c_int, c_size_t, c_loc
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_c_api_generated_elementary
    use scifort_c_api_generated_statistical_legacy
    use scifort_c_api_generated_beta_pairs
    use scifort_beta_pairs_bridge, only : pairs_incomplete_beta_xy_array
    use scifort_incomplete_beta, only : incomplete_beta_xy, beta_inverse_xy
    use scifort_special_elementary, only : native_agm => agm
    use scifort_special_elementary, only : native_cbrt => cbrt
    use scifort_special_elementary, only : native_cosdg => cosdg
    use scifort_special_elementary, only : native_cosm1 => cosm1
    use scifort_special_elementary, only : native_cotdg => cotdg
    use scifort_special_elementary, only : native_diric => diric
    use scifort_special_elementary, only : native_exp10 => exp10
    use scifort_special_elementary, only : native_exp2 => exp2
    use scifort_special_elementary, only : native_huber => huber
    use scifort_special_elementary, only : native_pseudo_huber => pseudo_huber
    use scifort_special_elementary, only : native_radian => radian
    use scifort_special_elementary, only : native_round => round
    use scifort_special_elementary, only : native_sinc => sinc
    use scifort_special_elementary, only : native_sindg => sindg
    use scifort_special_elementary, only : native_tandg => tandg
    use scifort_special_statistical_legacy, only : native_kolmogi => kolmogi
    use scifort_special_statistical_legacy, only : native_kolmogorov => kolmogorov
    use scifort_special_statistical_legacy, only : native_smirnov => smirnov
    use scifort_special_statistical_legacy, only : native_smirnovi => smirnovi
    use scifort_special_statistical_legacy, only : native_tklmbda => tklmbda
    implicit none
    real(dp), target :: inputs(3), values(3), other(3), third(3)
    real(dp) :: p, q, logp, logq, rp, rq, rlogp, rlogq, x, y, rx, ry
    real(dp) :: a(2), b(2), xx(2), yy(2), pp(2), qq(2), lp(2), lq(2)
    integer(c_int) :: status
    integer :: i

    call close(scifort_agm_f64(2.0_dp, 3.0_dp), &
        native_agm(2.0_dp, 3.0_dp))
    inputs = 2.0_dp
    call scifort_agm_vec_f64(3_c_size_t, c_loc(inputs), 3.0_dp, &
        c_loc(values), status)
    if (status /= 0) error stop 1
    do i = 1, 3
        call close(values(i), native_agm(2.0_dp, 3.0_dp))
    end do
    other = 3.0_dp
    call scifort_agm_elementwise_f64(3_c_size_t, inputs, other, &
        values, status)
    if (status /= 0) error stop 2
    do i = 1, 3
        call close(values(i), native_agm(2.0_dp, 3.0_dp))
    end do
    call close(scifort_cbrt_f64(-8.0_dp), &
        native_cbrt(-8.0_dp))
    inputs = -8.0_dp
    call scifort_cbrt_vec_f64(3_c_size_t, c_loc(inputs), &
        c_loc(values), status)
    if (status /= 0) error stop 1
    do i = 1, 3
        call close(values(i), native_cbrt(-8.0_dp))
    end do
    call scifort_cbrt_elementwise_f64(3_c_size_t, inputs, &
        values, status)
    if (status /= 0) error stop 2
    do i = 1, 3
        call close(values(i), native_cbrt(-8.0_dp))
    end do
    call close(scifort_cosdg_f64(35.0_dp), &
        native_cosdg(35.0_dp))
    inputs = 35.0_dp
    call scifort_cosdg_vec_f64(3_c_size_t, c_loc(inputs), &
        c_loc(values), status)
    if (status /= 0) error stop 1
    do i = 1, 3
        call close(values(i), native_cosdg(35.0_dp))
    end do
    call scifort_cosdg_elementwise_f64(3_c_size_t, inputs, &
        values, status)
    if (status /= 0) error stop 2
    do i = 1, 3
        call close(values(i), native_cosdg(35.0_dp))
    end do
    call close(scifort_cosm1_f64(0.01_dp), &
        native_cosm1(0.01_dp))
    inputs = 0.01_dp
    call scifort_cosm1_vec_f64(3_c_size_t, c_loc(inputs), &
        c_loc(values), status)
    if (status /= 0) error stop 1
    do i = 1, 3
        call close(values(i), native_cosm1(0.01_dp))
    end do
    call scifort_cosm1_elementwise_f64(3_c_size_t, inputs, &
        values, status)
    if (status /= 0) error stop 2
    do i = 1, 3
        call close(values(i), native_cosm1(0.01_dp))
    end do
    call close(scifort_cotdg_f64(35.0_dp), &
        native_cotdg(35.0_dp))
    inputs = 35.0_dp
    call scifort_cotdg_vec_f64(3_c_size_t, c_loc(inputs), &
        c_loc(values), status)
    if (status /= 0) error stop 1
    do i = 1, 3
        call close(values(i), native_cotdg(35.0_dp))
    end do
    call scifort_cotdg_elementwise_f64(3_c_size_t, inputs, &
        values, status)
    if (status /= 0) error stop 2
    do i = 1, 3
        call close(values(i), native_cotdg(35.0_dp))
    end do
    call close(scifort_diric_f64(0.4_dp, 5.0_dp), &
        native_diric(0.4_dp, 5))
    inputs = 0.4_dp
    call scifort_diric_vec_f64(3_c_size_t, c_loc(inputs), 5.0_dp, &
        c_loc(values), status)
    if (status /= 0) error stop 1
    do i = 1, 3
        call close(values(i), native_diric(0.4_dp, 5))
    end do
    other = 5.0_dp
    call scifort_diric_elementwise_f64(3_c_size_t, inputs, other, &
        values, status)
    if (status /= 0) error stop 2
    do i = 1, 3
        call close(values(i), native_diric(0.4_dp, 5))
    end do
    call close(scifort_exp10_f64(0.3_dp), &
        native_exp10(0.3_dp))
    inputs = 0.3_dp
    call scifort_exp10_vec_f64(3_c_size_t, c_loc(inputs), &
        c_loc(values), status)
    if (status /= 0) error stop 1
    do i = 1, 3
        call close(values(i), native_exp10(0.3_dp))
    end do
    call scifort_exp10_elementwise_f64(3_c_size_t, inputs, &
        values, status)
    if (status /= 0) error stop 2
    do i = 1, 3
        call close(values(i), native_exp10(0.3_dp))
    end do
    call close(scifort_exp2_f64(0.3_dp), &
        native_exp2(0.3_dp))
    inputs = 0.3_dp
    call scifort_exp2_vec_f64(3_c_size_t, c_loc(inputs), &
        c_loc(values), status)
    if (status /= 0) error stop 1
    do i = 1, 3
        call close(values(i), native_exp2(0.3_dp))
    end do
    call scifort_exp2_elementwise_f64(3_c_size_t, inputs, &
        values, status)
    if (status /= 0) error stop 2
    do i = 1, 3
        call close(values(i), native_exp2(0.3_dp))
    end do
    call close(scifort_huber_f64(2.0_dp, 3.0_dp), &
        native_huber(2.0_dp, 3.0_dp))
    inputs = 2.0_dp
    call scifort_huber_vec_f64(3_c_size_t, c_loc(inputs), 3.0_dp, &
        c_loc(values), status)
    if (status /= 0) error stop 1
    do i = 1, 3
        call close(values(i), native_huber(2.0_dp, 3.0_dp))
    end do
    other = 3.0_dp
    call scifort_huber_elementwise_f64(3_c_size_t, inputs, other, &
        values, status)
    if (status /= 0) error stop 2
    do i = 1, 3
        call close(values(i), native_huber(2.0_dp, 3.0_dp))
    end do
    call close(scifort_pseudo_huber_f64(2.0_dp, 3.0_dp), &
        native_pseudo_huber(2.0_dp, 3.0_dp))
    inputs = 2.0_dp
    call scifort_pseudo_huber_vec_f64(3_c_size_t, c_loc(inputs), 3.0_dp, &
        c_loc(values), status)
    if (status /= 0) error stop 1
    do i = 1, 3
        call close(values(i), native_pseudo_huber(2.0_dp, 3.0_dp))
    end do
    other = 3.0_dp
    call scifort_pseudo_huber_elementwise_f64(3_c_size_t, inputs, other, &
        values, status)
    if (status /= 0) error stop 2
    do i = 1, 3
        call close(values(i), native_pseudo_huber(2.0_dp, 3.0_dp))
    end do
    call close(scifort_radian_f64(35.0_dp, 12.0_dp, 10.0_dp), &
        native_radian(35.0_dp, 12.0_dp, 10.0_dp))
    inputs = 35.0_dp
    call scifort_radian_vec_f64(3_c_size_t, c_loc(inputs), 12.0_dp, 10.0_dp, &
        c_loc(values), status)
    if (status /= 0) error stop 1
    do i = 1, 3
        call close(values(i), native_radian(35.0_dp, 12.0_dp, 10.0_dp))
    end do
    other = 12.0_dp
    third = 10.0_dp
    call scifort_radian_elementwise_f64(3_c_size_t, inputs, other, third, &
        values, status)
    if (status /= 0) error stop 2
    do i = 1, 3
        call close(values(i), native_radian(35.0_dp, 12.0_dp, 10.0_dp))
    end do
    call close(scifort_round_f64(2.5_dp), &
        native_round(2.5_dp))
    inputs = 2.5_dp
    call scifort_round_vec_f64(3_c_size_t, c_loc(inputs), &
        c_loc(values), status)
    if (status /= 0) error stop 1
    do i = 1, 3
        call close(values(i), native_round(2.5_dp))
    end do
    call scifort_round_elementwise_f64(3_c_size_t, inputs, &
        values, status)
    if (status /= 0) error stop 2
    do i = 1, 3
        call close(values(i), native_round(2.5_dp))
    end do
    call close(scifort_sinc_f64(0.3_dp), &
        native_sinc(0.3_dp))
    inputs = 0.3_dp
    call scifort_sinc_vec_f64(3_c_size_t, c_loc(inputs), &
        c_loc(values), status)
    if (status /= 0) error stop 1
    do i = 1, 3
        call close(values(i), native_sinc(0.3_dp))
    end do
    call scifort_sinc_elementwise_f64(3_c_size_t, inputs, &
        values, status)
    if (status /= 0) error stop 2
    do i = 1, 3
        call close(values(i), native_sinc(0.3_dp))
    end do
    call close(scifort_sindg_f64(35.0_dp), &
        native_sindg(35.0_dp))
    inputs = 35.0_dp
    call scifort_sindg_vec_f64(3_c_size_t, c_loc(inputs), &
        c_loc(values), status)
    if (status /= 0) error stop 1
    do i = 1, 3
        call close(values(i), native_sindg(35.0_dp))
    end do
    call scifort_sindg_elementwise_f64(3_c_size_t, inputs, &
        values, status)
    if (status /= 0) error stop 2
    do i = 1, 3
        call close(values(i), native_sindg(35.0_dp))
    end do
    call close(scifort_tandg_f64(35.0_dp), &
        native_tandg(35.0_dp))
    inputs = 35.0_dp
    call scifort_tandg_vec_f64(3_c_size_t, c_loc(inputs), &
        c_loc(values), status)
    if (status /= 0) error stop 1
    do i = 1, 3
        call close(values(i), native_tandg(35.0_dp))
    end do
    call scifort_tandg_elementwise_f64(3_c_size_t, inputs, &
        values, status)
    if (status /= 0) error stop 2
    do i = 1, 3
        call close(values(i), native_tandg(35.0_dp))
    end do
    call close(scifort_kolmogi_f64(0.3_dp), &
        native_kolmogi(0.3_dp))
    inputs = 0.3_dp
    call scifort_kolmogi_vec_f64(3_c_size_t, c_loc(inputs), &
        c_loc(values), status)
    if (status /= 0) error stop 1
    do i = 1, 3
        call close(values(i), native_kolmogi(0.3_dp))
    end do
    call scifort_kolmogi_elementwise_f64(3_c_size_t, inputs, &
        values, status)
    if (status /= 0) error stop 2
    do i = 1, 3
        call close(values(i), native_kolmogi(0.3_dp))
    end do
    call close(scifort_kolmogorov_f64(0.8_dp), &
        native_kolmogorov(0.8_dp))
    inputs = 0.8_dp
    call scifort_kolmogorov_vec_f64(3_c_size_t, c_loc(inputs), &
        c_loc(values), status)
    if (status /= 0) error stop 1
    do i = 1, 3
        call close(values(i), native_kolmogorov(0.8_dp))
    end do
    call scifort_kolmogorov_elementwise_f64(3_c_size_t, inputs, &
        values, status)
    if (status /= 0) error stop 2
    do i = 1, 3
        call close(values(i), native_kolmogorov(0.8_dp))
    end do
    call close(scifort_smirnov_f64(5.0_dp, 0.3_dp), &
        native_smirnov(5, 0.3_dp))
    inputs = 5.0_dp
    call scifort_smirnov_vec_f64(3_c_size_t, c_loc(inputs), 0.3_dp, &
        c_loc(values), status)
    if (status /= 0) error stop 1
    do i = 1, 3
        call close(values(i), native_smirnov(5, 0.3_dp))
    end do
    other = 0.3_dp
    call scifort_smirnov_elementwise_f64(3_c_size_t, inputs, other, &
        values, status)
    if (status /= 0) error stop 2
    do i = 1, 3
        call close(values(i), native_smirnov(5, 0.3_dp))
    end do
    call close(scifort_smirnovi_f64(5.0_dp, 0.3_dp), &
        native_smirnovi(5, 0.3_dp))
    inputs = 5.0_dp
    call scifort_smirnovi_vec_f64(3_c_size_t, c_loc(inputs), 0.3_dp, &
        c_loc(values), status)
    if (status /= 0) error stop 1
    do i = 1, 3
        call close(values(i), native_smirnovi(5, 0.3_dp))
    end do
    other = 0.3_dp
    call scifort_smirnovi_elementwise_f64(3_c_size_t, inputs, other, &
        values, status)
    if (status /= 0) error stop 2
    do i = 1, 3
        call close(values(i), native_smirnovi(5, 0.3_dp))
    end do
    call close(scifort_tklmbda_f64(0.5_dp, 0.25_dp), &
        native_tklmbda(0.5_dp, 0.25_dp))
    inputs = 0.5_dp
    call scifort_tklmbda_vec_f64(3_c_size_t, c_loc(inputs), 0.25_dp, &
        c_loc(values), status)
    if (status /= 0) error stop 1
    do i = 1, 3
        call close(values(i), native_tklmbda(0.5_dp, 0.25_dp))
    end do
    other = 0.25_dp
    call scifort_tklmbda_elementwise_f64(3_c_size_t, inputs, other, &
        values, status)
    if (status /= 0) error stop 2
    do i = 1, 3
        call close(values(i), native_tklmbda(0.5_dp, 0.25_dp))
    end do
    call incomplete_beta_xy(2.5_dp, 3.5_dp, 0.4_dp, 0.6_dp, rp, rq, rlogp, rlogq)
    call scifort_incomplete_beta_xy_f64(2.5_dp, 3.5_dp, 0.4_dp, 0.6_dp, &
        p, q, logp, logq, status)
    if (status /= 0) error stop 3
    call close(p, rp)
    call close(q, rq)
    call close(logp, rlogp)
    call close(logq, rlogq)
    call beta_inverse_xy(2.5_dp, 3.5_dp, p, q, rx, ry)
    call scifort_beta_inverse_xy_f64(2.5_dp, 3.5_dp, p, q, x, y, status)
    if (status /= 0) error stop 4
    call close(x, rx)
    call close(y, ry)
    a = 2.5_dp
    b = 3.5_dp
    xx = 0.4_dp
    yy = 0.6_dp
    call scifort_incomplete_beta_xy_array_f64(2_c_int, a, b, xx, yy, pp, qq, lp, lq, status)
    if (status /= 0) error stop 5
    call close(pp(2), rp)
    call scifort_beta_inverse_xy_array_f64(2_c_int, a, b, pp, qq, xx, yy, status)
    if (status /= 0) error stop 6
    call close(xx(2), rx)
    call pairs_incomplete_beta_xy_array(a, b(:1), xx, yy, pp, qq, lp, lq, status)
    if (status /= 1) error stop 7
    print *, "elementary/statistical C API: PASS"
contains
    subroutine close(actual, expected)
        real(dp), intent(in) :: actual !! computed result
        real(dp), intent(in) :: expected !! native reference result
        if (ieee_is_nan(actual)) error stop 8
        if (abs(actual-expected) > 3.0e-14_dp * max(1.0_dp, abs(expected))) error stop 9
    end subroutine close
end program test_elementary_statistical_c_api
