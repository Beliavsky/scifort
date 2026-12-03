! SPDX-License-Identifier: MIT
program test_sampling_nd_c_api
    use scifort_kinds, only : dp
    use scifort_random, only : rng_state, rng_seed, rng_get_state
    use scifort_sampling_bridge, only : sample_normal, sample_poisson_binom
    use scifort_sampling_nd_bridge, only : sample_normal_nd, sample_poisson_binom_nd
    use, intrinsic :: iso_fortran_env, only : int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    implicit none
    type(rng_state) :: state, reference
    real(dp) :: samples(3), expected(3), loc(3), scale(3), p(2,3)
    integer(int64) :: actual_state(6), expected_state(6)
    integer :: status, j

    loc = [0.0_dp, 2.0_dp, 4.0_dp]
    scale = [1.0_dp, -1.0_dp, 2.0_dp]
    call rng_seed(state, 123_int64)
    call rng_seed(reference, 123_int64)
    call sample_normal_nd(state, samples, loc, scale, status)
    if (status /= 0 .or. .not. ieee_is_nan(samples(2))) stop 1
    do j = 1, 3
        call sample_normal(reference, expected(j:j), loc(j), scale(j))
    end do
    if (any(samples([1,3]) /= expected([1,3]))) stop 2
    call rng_get_state(state, actual_state)
    call rng_get_state(reference, expected_state)
    if (any(actual_state /= expected_state)) stop 3
    call sample_normal_nd(state, samples, loc, scale(:2), status)
    if (status /= 1) stop 4
    call rng_get_state(state, actual_state)
    if (any(actual_state /= expected_state)) stop 5
    call sample_normal_nd(state, samples(:0), loc(:0), scale(:0), status)
    if (status /= 0) stop 6
    p = reshape([0.0_dp, 1.0_dp, -1.0_dp, 0.2_dp, 0.3_dp, 0.7_dp], [2,3])
    call sample_poisson_binom_nd(state, samples, p, loc, status)
    do j = 1, 3
        call sample_poisson_binom(reference, expected(j:j), p(:,j), loc(j))
    end do
    if (status /= 0 .or. .not. ieee_is_nan(samples(2))) stop 7
    if (any(samples([1,3]) /= expected([1,3]))) stop 8
    call rng_get_state(state, actual_state)
    call rng_get_state(reference, expected_state)
    if (any(actual_state /= expected_state)) stop 9
    print '(a)', 'test_sampling_nd_c_api passed'
end program test_sampling_nd_c_api
