! SPDX-License-Identifier: MIT
program test_censored_nd_c_api
    !! Independent native vector comparisons and assumed-shape guards for grouped reductions.
    use scifort_kinds, only : dp
    use scifort_censored_bridge, only : censored_normal_loglikelihood, censored_gamma_nnlf
    use scifort_censored_nd_bridge, only : censored_nd_normal_loglikelihood, &
        censored_nd_normal_nnlf, censored_nd_gamma_nnlf
    use, intrinsic :: ieee_arithmetic, only : ieee_is_negative, ieee_is_nan
    implicit none
    real(dp) :: u(6), l(2), a(4), b(4), empty(0), values(2), scalar(1), expected
    integer :: out_shape(2), rank_out, status, old_status, row
    integer :: du(2), dl(2), dr(2), di(2)

    u = [0.2_dp, 0.4_dp, 0.6_dp, 0.8_dp, 1.0_dp, 1.2_dp]
    l = [0.1_dp, 0.2_dp]
    a = [0.3_dp, 0.4_dp, 0.7_dp, 0.8_dp]
    b = a + 0.15_dp
    du = [2, 3]
    dl = [2, 1]
    dr = [2, 0]
    di = [2, 2]
    call censored_nd_normal_loglikelihood(u, l, empty, a, b, du, dl, dr, di, &
        0.0_dp, 1.0_dp, 2, 0, values, out_shape, rank_out, status)
    if (status /= 0 .or. rank_out /= 1 .or. any(out_shape /= [2, 0])) stop 1
    do row = 1, 2
        call censored_normal_loglikelihood(u(row:6:2), l(row:row), empty, &
            a(row:4:2), b(row:4:2), 0.0_dp, 1.0_dp, expected, old_status)
        if (old_status /= 0 .or. values(row) /= expected) stop 2
    end do
    call censored_nd_gamma_nnlf(u, l, empty, a, b, du, dl, dr, di, &
        2.0_dp, 0.0_dp, 1.0_dp, 2, 1, values, out_shape, rank_out, status)
    if (status /= 0 .or. rank_out /= 2 .or. any(out_shape /= [2, 1])) stop 3
    do row = 1, 2
        call censored_gamma_nnlf(u(row:6:2), l(row:row), empty, a(row:4:2), b(row:4:2), &
            2.0_dp, 0.0_dp, 1.0_dp, expected, old_status)
        if (old_status /= 0 .or. values(row) /= expected) stop 4
    end do
    call censored_nd_normal_loglikelihood(u, l, empty, a, b, du, dl, dr, di, &
        0.0_dp, 1.0_dp, 0, 0, scalar, out_shape, rank_out, status)
    call censored_normal_loglikelihood(u, l, empty, a, b, 0.0_dp, 1.0_dp, expected, old_status)
    if (status /= 0 .or. rank_out /= 0 .or. scalar(1) /= expected) stop 5
    call censored_nd_normal_loglikelihood(u, l, empty, a, b, du, dl, dr, di, &
        0.0_dp, 1.0_dp, 2, 0, scalar, out_shape, rank_out, status)
    if (status /= 1) stop 6
    call censored_nd_normal_loglikelihood(u, l, empty, a, b, du, [2], dr, di, &
        0.0_dp, 1.0_dp, 2, 0, values, out_shape, rank_out, status)
    if (status /= 1) stop 7
    call censored_nd_normal_loglikelihood(u, l, empty, a, b(:3), du, dl, dr, di, &
        0.0_dp, 1.0_dp, 2, 0, values, out_shape, rank_out, status)
    if (status /= 1) stop 8
    call censored_nd_normal_loglikelihood(u, l, empty, a, b, du, dl, dr, di, &
        0.0_dp, 1.0_dp, 3, 0, values, out_shape, rank_out, status)
    if (status /= 2) stop 9
    call censored_nd_normal_nnlf(empty, empty, empty, empty, empty, &
        [2, 0], [2, 0], [2, 0], [2, 0], 0.0_dp, 1.0_dp, 2, 0, &
        values, out_shape, rank_out, status)
    if (status /= 0 .or. any(values /= 0.0_dp)) stop 10
    if (.not. all(ieee_is_negative(values))) stop 11
    call censored_nd_normal_nnlf(u, l, empty, a, b, du, dl, dr, di, &
        0.0_dp, -1.0_dp, 2, 0, values, out_shape, rank_out, status)
    if (status /= 2 .or. .not. all(ieee_is_nan(values))) stop 12
    print '(a)', 'censored ND native checks passed'
end program test_censored_nd_c_api
