! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
program test_hypergeom_quantile_tails
    use, intrinsic :: iso_c_binding, only : c_int, c_size_t, c_loc
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan
    use scifort_kinds, only : dp
    use scifort_hypergeom, only : hypergeom_ppf, hypergeom_isf, hypergeom_cdf, hypergeom_sf
    use scifort_c_api_generated_hypergeom, only : scifort_hypergeom_ppf_vec_f64, &
        scifort_hypergeom_isf_vec_f64, scifort_hypergeom_ppf_elementwise_f64, &
        scifort_hypergeom_isf_elementwise_f64
    implicit none
    real(dp), target :: probabilities(6), bulk(6), populations(6), successes(6), draws(6), locs(6)
    real(dp) :: q, tail, nan
    real(dp) :: median_probabilities(3), median_ppf(3), median_isf(3)
    real(dp), parameter :: expected_ppf(6) = [100.0_dp,111.0_dp,120.0_dp,142.0_dp,157.0_dp,174.0_dp]
    real(dp), parameter :: expected_isf(6) = [100.0_dp,89.0_dp,81.0_dp,62.0_dp,50.0_dp,37.0_dp]
    integer :: i, checks
    integer(c_int) :: status

    checks = 0
    nan = ieee_value(0.0_dp,ieee_quiet_nan)
    probabilities = [0.51_dp,0.9_dp,0.99_dp,1.0_dp-1e-6_dp,1.0_dp-1e-10_dp,nearest(1.0_dp,-1.0_dp)]
    ! References use exact binomial-coefficient sums and the exact binary64 inputs.
    do i = 1, size(probabilities)
        tail = 1.0_dp-probabilities(i)
        q = hypergeom_ppf(probabilities(i),10000.0_dp,2500.0_dp,400.0_dp)
        call check(q == expected_ppf(i),'exact upper-tail ppf')
        call check(hypergeom_sf(q,10000.0_dp,2500.0_dp,400.0_dp) <= tail,'ppf upper-tail bracket')
        call check(hypergeom_sf(q-1.0_dp,10000.0_dp,2500.0_dp,400.0_dp) > tail,'ppf predecessor bracket')
        call check(q == hypergeom_isf(tail,10000.0_dp,2500.0_dp,400.0_dp),'ppf/isf tail agreement')
        q = hypergeom_isf(probabilities(i),10000.0_dp,2500.0_dp,400.0_dp)
        call check(q == expected_isf(i),'exact lower-tail isf')
        call check(hypergeom_cdf(q,10000.0_dp,2500.0_dp,400.0_dp) >= tail,'isf lower-tail bracket')
        call check(hypergeom_cdf(q-1.0_dp,10000.0_dp,2500.0_dp,400.0_dp) < tail,'isf predecessor bracket')
        call check(q == hypergeom_ppf(tail,10000.0_dp,2500.0_dp,400.0_dp),'isf/ppf tail agreement')
    end do
    call check(all(hypergeom_ppf(probabilities,10000.0_dp,2500.0_dp,400.0_dp) == expected_ppf), &
        'elemental ppf agreement')
    call check(all(hypergeom_isf(probabilities,10000.0_dp,2500.0_dp,400.0_dp) == expected_isf), &
        'elemental isf agreement')
    call check(all(hypergeom_ppf(probabilities,10000.0_dp,2500.0_dp,400.0_dp,-17.25_dp) &
        == expected_ppf-17.25_dp),'shifted ppf')
    call check(all(hypergeom_isf(probabilities,10000.0_dp,2500.0_dp,400.0_dp,17.25_dp) &
        == expected_isf+17.25_dp),'shifted isf')
    call check(all(hypergeom_ppf(probabilities,10.0_dp,0.0_dp,4.0_dp) == 0.0_dp),'zero successes')
    call check(all(hypergeom_isf(probabilities,10.0_dp,10.0_dp,4.0_dp) == 4.0_dp),'all successes')
    call check(hypergeom_ppf(0.0_dp,10.0_dp,10.0_dp,4.0_dp) == 3.0_dp,'ppf zero endpoint')
    call check(hypergeom_ppf(1.0_dp,10.0_dp,10.0_dp,4.0_dp) == 4.0_dp,'ppf one endpoint')
    call check(hypergeom_isf(1.0_dp,10.0_dp,10.0_dp,4.0_dp) == 3.0_dp,'isf one endpoint')
    call check(hypergeom_isf(0.0_dp,10.0_dp,10.0_dp,4.0_dp) == 4.0_dp,'isf zero endpoint')
    call check(ieee_is_nan(hypergeom_ppf(nan,10000.0_dp,2500.0_dp,400.0_dp)),'ppf NaN probability')
    call check(ieee_is_nan(hypergeom_isf(nan,10000.0_dp,2500.0_dp,400.0_dp)),'isf NaN probability')
    call scifort_hypergeom_ppf_vec_f64(6_c_size_t,c_loc(probabilities),10000.0_dp,2500.0_dp, &
        400.0_dp,0.0_dp,c_loc(bulk),status)
    call check(status == 0,'bulk ppf C ABI status')
    call check(all(bulk == expected_ppf),'bulk ppf C ABI agreement')
    call scifort_hypergeom_isf_vec_f64(6_c_size_t,c_loc(probabilities),10000.0_dp,2500.0_dp, &
        400.0_dp,0.0_dp,c_loc(bulk),status)
    call check(status == 0,'bulk isf C ABI status')
    call check(all(bulk == expected_isf),'bulk isf C ABI agreement')
    populations = 10000.0_dp
    successes = 2500.0_dp
    draws = 400.0_dp
    locs = -17.25_dp
    call scifort_hypergeom_ppf_elementwise_f64(6_c_size_t,probabilities,populations, &
        successes,draws,locs,bulk,status)
    call check(status == 0,'elementwise ppf C ABI status')
    call check(all(bulk == expected_ppf-17.25_dp),'elementwise ppf C ABI agreement')
    call scifort_hypergeom_isf_elementwise_f64(6_c_size_t,probabilities,populations, &
        successes,draws,locs,bulk,status)
    call check(status == 0,'elementwise isf C ABI status')
    call check(all(bulk == expected_isf-17.25_dp),'elementwise isf C ABI agreement')
    median_probabilities = [nearest(0.5_dp,-1.0_dp),0.5_dp,nearest(0.5_dp,1.0_dp)]
    median_ppf = hypergeom_ppf(median_probabilities,40.0_dp,20.0_dp,11.0_dp)
    median_isf = hypergeom_isf(median_probabilities,40.0_dp,20.0_dp,11.0_dp)
    call check(all(median_ppf(2:) >= median_ppf(:2)),'ppf monotonicity around one half')
    call check(all(median_isf(2:) <= median_isf(:2)),'isf monotonicity around one half')
    median_ppf = hypergeom_ppf(median_probabilities,10000.0_dp,5000.0_dp,401.0_dp)
    median_isf = hypergeom_isf(median_probabilities,10000.0_dp,5000.0_dp,401.0_dp)
    call check(all(median_ppf(2:) >= median_ppf(:2)),'large-population ppf monotonicity')
    call check(all(median_isf(2:) <= median_isf(:2)),'large-population isf monotonicity')
    print '(a,i0,a)', 'Hypergeometric quantile tails: ',checks,' checks passed.'
contains
    subroutine check(ok, label)
        logical, intent(in) :: ok !! assertion outcome
        character(*), intent(in) :: label !! assertion context
        if (.not. ok) then
            print '(a)', 'FAIL: '//label
            error stop 1
        end if
        checks = checks+1
    end subroutine check
end program test_hypergeom_quantile_tails
