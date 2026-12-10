! SPDX-License-Identifier: MIT
program test_resampling_c_api
    use, intrinsic :: iso_c_binding, only : c_int, c_double, c_int64_t
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_random, only : rng_state, rng_seed, rng_get_state, rng_uniform
    use scifort_normal, only : normal_ppf
    use scifort_descriptive, only : mean
    use scifort_hypothesis, only : ttest_1samp, ttest_ind, ttest_result
    use scifort_resampling, only : bootstrap, permutation_test, monte_carlo_test, power, &
        bootstrap_result, permutation_test_result, monte_carlo_test_result, power_result
    use scifort_c_api_generated_resampling
    implicit none
    real(c_double) :: x(4,1),y(4,1),loc(1),scale(1)
    real(c_double) :: statistic(1),standard_error(1),confidence_low(1),confidence_high(1)
    real(c_double) :: pvalue(1),probability(1),distribution(11,1)
    integer(c_int) :: count(1),native_status(1),exact(1),status
    integer(c_int64_t) :: state(6),expected_state(6)
    type(rng_state) :: native
    type(bootstrap_result) :: br
    type(permutation_test_result) :: pr
    type(monte_carlo_test_result) :: mr
    type(power_result) :: pw
    x(:,1) = [0.2_dp,1.3_dp,0.8_dp,2.1_dp]
    y(:,1) = [0.4_dp,1.7_dp,1.1_dp,2.8_dp]
    loc = 0.0_dp
    scale = 1.0_dp
    call rng_seed(native,77)
    call rng_get_state(native,state)
    call scifort_bootstrap_one_slices_f64( &
        4, 1, 11, x, state, 0, &
        11, 0, 0.9_dp, 1, 0, statistic, &
        standard_error, confidence_low, confidence_high, count, native_status, distribution, &
        status)
    call check(status == 0 .and. native_status(1) == 0,"transport bootstrap_one")
    call rng_seed(native,77)
    br = bootstrap(x(:,1),one_stat,native,11,0.9_dp,method="percentile")
    call check(statistic(1) == br%statistic,"native bootstrap_one statistic")
    call check(standard_error(1) == br%standard_error,"native bootstrap_one standard_error")
    call check(confidence_low(1) == br%confidence_low,"native bootstrap_one confidence_low")
    call check(confidence_high(1) == br%confidence_high,"native bootstrap_one confidence_high")
    call check(count(1) == br%n_resamples,"native bootstrap_one count")
    call check(all(distribution(:,1) == br%bootstrap_distribution),"native bootstrap_one distribution")
    call rng_get_state(native,expected_state)
    call check(all(state == expected_state),"stream bootstrap_one")
    call rng_seed(native,77)
    call rng_get_state(native,state)
    call scifort_bootstrap_two_slices_f64( &
        4, 4, 1, 11, x, y, &
        state, 0, 11, 0, 0.9_dp, 1, &
        0, 0, statistic, standard_error, confidence_low, confidence_high, &
        count, native_status, distribution, status)
    call check(status == 0 .and. native_status(1) == 0,"transport bootstrap_two")
    call rng_seed(native,77)
    br = bootstrap(x(:,1),y(:,1),two_stat,native,11,0.9_dp,method="percentile")
    call check(statistic(1) == br%statistic,"native bootstrap_two statistic")
    call check(standard_error(1) == br%standard_error,"native bootstrap_two standard_error")
    call check(confidence_low(1) == br%confidence_low,"native bootstrap_two confidence_low")
    call check(confidence_high(1) == br%confidence_high,"native bootstrap_two confidence_high")
    call check(count(1) == br%n_resamples,"native bootstrap_two count")
    call check(all(distribution(:,1) == br%bootstrap_distribution),"native bootstrap_two distribution")
    call rng_get_state(native,expected_state)
    call check(all(state == expected_state),"stream bootstrap_two")
    call rng_seed(native,77)
    call rng_get_state(native,state)
    call scifort_permutation_test_slices_f64( &
        4, 4, 1, 11, x, y, &
        state, 0, 11, 0, 0, 0, &
        statistic, pvalue, count, native_status, exact, distribution, &
        status)
    call check(status == 0 .and. native_status(1) == 0,"transport permutation_test")
    call rng_seed(native,77)
    pr = permutation_test(x(:,1),y(:,1),two_stat,native,11)
    call check(statistic(1) == pr%statistic,"native permutation_test statistic")
    call check(pvalue(1) == pr%pvalue,"native permutation_test pvalue")
    call check(count(1) == pr%n_resamples,"native permutation_test count")
    call check(exact(1) == merge(1,0,pr%exact),"native permutation_test exact")
    call check(all(distribution(:,1) == pr%null_distribution),"native permutation_test distribution")
    call rng_get_state(native,expected_state)
    call check(all(state == expected_state),"stream permutation_test")
    call rng_seed(native,77)
    call rng_get_state(native,state)
    call scifort_monte_carlo_one_slices_f64( &
        4, 1, 11, x, state, 0, &
        11, 0, 0, 0.0_dp, 1.0_dp, 0, &
        statistic, pvalue, count, native_status, distribution, status)
    call check(status == 0 .and. native_status(1) == 0,"transport monte_carlo_one")
    call rng_seed(native,77)
    mr = monte_carlo_test(x(:,1),generate,one_stat,native,11)
    call check(statistic(1) == mr%statistic,"native monte_carlo_one statistic")
    call check(pvalue(1) == mr%pvalue,"native monte_carlo_one pvalue")
    call check(count(1) == mr%n_resamples,"native monte_carlo_one count")
    call check(all(distribution(:,1) == mr%null_distribution),"native monte_carlo_one distribution")
    call rng_get_state(native,expected_state)
    call check(all(state == expected_state),"stream monte_carlo_one")
    call rng_seed(native,77)
    call rng_get_state(native,state)
    call scifort_monte_carlo_two_slices_f64( &
        4, 4, 1, 11, x, y, &
        state, 0, 11, 0, 0, 0.0_dp, &
        1.0_dp, 0, 0.0_dp, 1.0_dp, 0, statistic, &
        pvalue, count, native_status, distribution, status)
    call check(status == 0 .and. native_status(1) == 0,"transport monte_carlo_two")
    call rng_seed(native,77)
    mr = monte_carlo_test(x(:,1),y(:,1),generate,generate,two_stat,native,11)
    call check(statistic(1) == mr%statistic,"native monte_carlo_two statistic")
    call check(pvalue(1) == mr%pvalue,"native monte_carlo_two pvalue")
    call check(count(1) == mr%n_resamples,"native monte_carlo_two count")
    call check(all(distribution(:,1) == mr%null_distribution),"native monte_carlo_two distribution")
    call rng_get_state(native,expected_state)
    call check(all(state == expected_state),"stream monte_carlo_two")
    call rng_seed(native,77)
    call rng_get_state(native,state)
    call scifort_power_one_slices_f64( &
        1, 11, loc, scale, state, 11, &
        0, 0, 4, 0.0_dp, 0.2_dp, probability, &
        count, native_status, distribution, status)
    call check(status == 0 .and. native_status(1) == 0,"transport power_one")
    call rng_seed(native,77)
    pw = power(generate,one_pvalue,4,native,0.2_dp,11)
    call check(probability(1) == pw%power,"native power_one power")
    call check(count(1) == pw%n_resamples,"native power_one count")
    call check(all(distribution(:,1) == pw%pvalues),"native power_one distribution")
    call rng_get_state(native,expected_state)
    call check(all(state == expected_state),"stream power_one")
    call rng_seed(native,77)
    call rng_get_state(native,state)
    call scifort_power_two_slices_f64( &
        1, 11, loc, scale, loc, scale, &
        state, 11, 0, 0, 0, 4, &
        4, 0, 0.2_dp, probability, count, native_status, &
        distribution, status)
    call check(status == 0 .and. native_status(1) == 0,"transport power_two")
    call rng_seed(native,77)
    pw = power(generate,generate,two_pvalue,4,4,native,0.2_dp,11)
    call check(probability(1) == pw%power,"native power_two power")
    call check(count(1) == pw%n_resamples,"native power_two count")
    call check(all(distribution(:,1) == pw%pvalues),"native power_two distribution")
    call rng_get_state(native,expected_state)
    call check(all(state == expected_state),"stream power_two")
    print '(a)', 'resampling native/C agreement: PASS'
contains
    pure function one_stat(sample) result(value)
        real(dp), intent(in) :: sample(:) !! observations; unrestricted length
        real(dp) :: value
        value = mean(sample)
    end function one_stat
    pure function two_stat(first,second) result(value)
        real(dp), intent(in) :: first(:) !! first observations; unrestricted length
        real(dp), intent(in) :: second(:) !! second observations; independent length
        real(dp) :: value
        value = mean(first)-mean(second)
    end function two_stat
    subroutine generate(stream,sample)
        type(rng_state), intent(inout) :: stream !! explicit stream advanced per output
        real(dp), intent(out) :: sample(:) !! requested output; unrestricted length
        integer :: i
        do i=1,size(sample)
            sample(i) = normal_ppf(rng_uniform(stream))
        end do
    end subroutine generate
    pure function one_pvalue(sample) result(value)
        real(dp), intent(in) :: sample(:) !! observations; at least two for a valid t test
        real(dp) :: value
        type(ttest_result) :: t
        t = ttest_1samp(sample,0.0_dp)
        value = t%pvalue
    end function one_pvalue
    pure function two_pvalue(first,second) result(value)
        real(dp), intent(in) :: first(:) !! first observations; at least two for a valid t test
        real(dp), intent(in) :: second(:) !! second observations; at least two; independent length
        real(dp) :: value
        type(ttest_result) :: t
        t = ttest_ind(first,second)
        value = t%pvalue
    end function two_pvalue
    subroutine check(condition,label)
        logical, intent(in) :: condition !! assertion that must hold
        character(len=*), intent(in) :: label !! failing comparison description
        if (.not. condition) then
            print *, 'FAIL ',label
            error stop 1
        end if
    end subroutine check
end program test_resampling_c_api
