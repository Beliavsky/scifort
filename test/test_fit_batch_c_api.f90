! SPDX-License-Identifier: MIT
program test_fit_batch_c_api
    use scifort_kinds, only : dp
    use scifort_fit_batch_bridge, only : fit_batch_normal
    use scifort_fit_bridge, only : fit_normal
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_nan
    implicit none
    real(dp) :: data(2,3), lower(2), upper(2), guess(2,3), params(2,3), nllf(3)
    real(dp) :: reference(2), objective
    integer :: iterations(3), evaluations(3), fit_status(3), success(3), adapter(3), status
    integer :: it, ev, fs, ok, st, j

    data = reshape([0.0_dp, 1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp], [2,3])
    data(1,2) = ieee_value(0.0_dp, ieee_quiet_nan)
    lower = [0.0_dp, 1.0_dp]
    upper = lower
    guess = 0.0_dp
    call fit_batch_normal(data, lower, upper, guess, 0, 100, 1.e-8_dp, params, nllf, &
        iterations, evaluations, fit_status, success, adapter, status)
    if (status /= 0 .or. any(adapter /= [0,2,0])) stop 1
    if (.not. all(ieee_is_nan(params(:,2)))) stop 2
    do j = 1, 3, 2
        call fit_normal(data(:,j), lower, upper, guess(:,j), 0, 100, 1.e-8_dp, &
            reference, objective, it, ev, fs, ok, st)
        if (any(params(:,j) /= reference) .or. nllf(j) /= objective) stop 3
        if (iterations(j) /= it .or. evaluations(j) /= ev .or. fit_status(j) /= fs) stop 4
    end do
    call fit_batch_normal(data, lower, upper, guess, 2, 100, 1.e-8_dp, params, nllf, &
        iterations, evaluations, fit_status, success, adapter, status)
    if (status /= 2) stop 5
    call fit_batch_normal(data, lower, upper, guess, 0, 100, 1.e-8_dp, params(:,1:2), nllf, &
        iterations, evaluations, fit_status, success, adapter, status)
    if (status /= 1) stop 6
    print '(a)', 'test_fit_batch_c_api passed'
end program test_fit_batch_c_api
