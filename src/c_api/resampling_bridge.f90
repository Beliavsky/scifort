! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_resampling_bridge
    use, intrinsic :: iso_fortran_env, only : int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_random, only : rng_state, rng_uniform
    use scifort_normal, only : normal_ppf
    use scifort_exponential, only : exponential_ppf
    use scifort_uniform, only : uniform_ppf
    use scifort_descriptive, only : mean, quantile, variance, standard_deviation
    use scifort_hypothesis, only : ttest_1samp, ttest_ind, ttest_rel, ttest_result
    use scifort_resampling, only : bootstrap, permutation_test, monte_carlo_test, native_power => power, &
        bootstrap_result, permutation_test_result, monte_carlo_test_result, power_result
    implicit none
    private
    public :: slices_bootstrap_one
    public :: slices_bootstrap_two
    public :: slices_permutation_test
    public :: slices_monte_carlo_one
    public :: slices_monte_carlo_two
    public :: slices_power_one
    public :: slices_power_two
    public :: helpers_generate, helpers_statistic, helpers_pvalue_one, helpers_pvalue_two
contains

    recursive subroutine helpers_generate(state, generator_code, loc, scale, samples, status)
        !! Fill requested observations using the same inverse-transform path as built-in resampling.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit stream advanced only for valid parameters
        integer, intent(in) :: generator_code !! 0 norm; 1 expon; 2 uniform
        real(dp), intent(in) :: loc !! finite generator location
        real(dp), intent(in) :: scale !! finite positive generator scale
        real(dp), intent(out) :: samples(:) !! shape (n_samples); requested observations; empty permitted
        integer, intent(out) :: status !! 0 success; 1 invalid parameters; output undefined on failure
        status = 1
        if (generator_code < 0 .or. generator_code > 2) return
        if (.not. valid_generator(loc,scale)) return
        call generate_sample(state,samples,generator_code,loc,scale)
        status = 0
    end subroutine

    recursive pure subroutine helpers_statistic(x, statistic_code, value, status)
        !! Evaluate a built-in statistic without filtering the caller's observations.
        !! @dimension n_x = size(x)
        !! @require n_x >= 0
        real(dp), intent(in) :: x(:) !! shape (n_x); observations; empty input gives native NaN
        integer, intent(in) :: statistic_code !! 0 mean; 1 median; 2 sample SD; 3 sample variance
        real(dp), intent(out) :: value !! native statistic, including numerical NaN or infinity
        integer, intent(out) :: status !! 0 valid selector; 1 invalid selector
        status = 1
        value = quiet_nan(0.0_dp)
        if (statistic_code < 0 .or. statistic_code > 3) return
        value = evaluate_statistic(x,statistic_code)
        status = 0
    end subroutine

    recursive pure subroutine helpers_pvalue_one(x, popmean, alternative_code, value, status)
        !! Evaluate the native one-sample t-test p-value for a generated sample.
        !! @dimension n_x = size(x)
        !! @require n_x >= 0
        real(dp), intent(in) :: x(:) !! shape (n_x); observations; fewer than two give native NaN
        real(dp), intent(in) :: popmean !! finite null population mean
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        real(dp), intent(out) :: value !! native p-value, including numerical NaN
        integer, intent(out) :: status !! 0 valid options; 1 invalid options
        type(ttest_result) :: r
        status = 1
        value = quiet_nan(0.0_dp)
        if (alternative_code < 0 .or. alternative_code > 2) return
        if (.not. ieee_is_finite(popmean)) return
        r = ttest_1samp(x,popmean,alternative_name(alternative_code))
        value = r%pvalue
        status = 0
    end subroutine

    recursive pure subroutine helpers_pvalue_two(x, y, test_code, alternative_code, value, status)
        !! Evaluate native pooled, Welch or paired t-test p-values.
        !! Sample lengths are independent except that paired tests require n_x=n_y.
        !! @dimension n_x = size(x)
        !! @require n_x >= 0
        !! @dimension n_y = size(y)
        !! @require n_y >= 0
        real(dp), intent(in) :: x(:) !! shape (n_x); first observations; empty gives native NaN
        real(dp), intent(in) :: y(:) !! shape (n_y); second observations; empty gives native NaN
        integer, intent(in) :: test_code !! 0 pooled t; 1 Welch t; 2 paired t
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        real(dp), intent(out) :: value !! native p-value, including numerical NaN
        integer, intent(out) :: status !! 0 valid options; 1 invalid options or paired lengths
        type(ttest_result) :: r
        status = 1
        value = quiet_nan(0.0_dp)
        if (alternative_code < 0 .or. alternative_code > 2) return
        if (test_code < 0 .or. test_code > 2) return
        if (test_code == 2) then
            if (size(x) /= size(y)) return
            r = ttest_rel(x,y,alternative_name(alternative_code))
        else
            r = ttest_ind(x,y,test_code == 0,alternative_name(alternative_code))
        end if
        value = r%pvalue
        status = 0
    end subroutine

    subroutine slices_bootstrap_one( &
        x, state, statistic_code, n_resamples, alternative_code, confidence_level, &
        method_code, nan_policy, statistic, standard_error, confidence_low, confidence_high, &
        count, native_status, distribution, status)
        !! Native bootstrap by independent columns; columns visit in increasing order.
        !! n_draws=n_resamples; output capacity includes NaN padding after count.
        !! @dimension n_x = size(x,1)
        !! @require n_x >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        !! @dimension n_draws = size(distribution,1)
        !! @require n_draws >= 1
        real(dp), intent(in) :: x(:, :) !! shape (n_x,n_slices); first observation columns
        type(rng_state), intent(inout) :: state !! explicit RNG state; committed after successful transport
        integer, intent(in) :: statistic_code !! 0 mean; 1 median; 2 sample SD; 3 sample variance; two-sample differences
        integer, intent(in) :: n_resamples !! replicates, 2 through INT_MAX/2
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        real(dp), intent(in) :: confidence_level !! confidence level strictly between 0 and 1
        integer, intent(in) :: method_code !! 0 BCa; 1 percentile; 2 basic
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); observed native statistic
        real(dp), allocatable, intent(out) :: standard_error(:) !! shape (n_slices); sample SD of bootstrap replicates
        real(dp), allocatable, intent(out) :: confidence_low(:) !! shape (n_slices); lower confidence endpoint
        real(dp), allocatable, intent(out) :: confidence_high(:) !! shape (n_slices); upper confidence endpoint
        integer, allocatable, intent(out) :: count(:) !! shape (n_slices); actual replicate count; zero for numerical failure
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 valid; 1 undefined numerical result
        real(dp), allocatable, intent(out) :: distribution(:, :) !! shape (n_draws,n_slices); replicates; unused capacity is NaN
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch; 4 invalid RNG
        type(bootstrap_result) :: r
        type(rng_state) :: trial
        integer :: i, ns, m
        real(dp), allocatable :: a(:), b(:)

        status = 1
        if (n_resamples < 2 .or. n_resamples > huge(0)/2) return
        if (alternative_code < 0 .or. alternative_code > 2) return
        ns = size(x,2)
        if (int(n_resamples,int64)*int(ns,int64) > int(huge(0),int64)) return
        if (nan_policy < 0 .or. nan_policy > 2) return
        if (statistic_code < 0 .or. statistic_code > 3) return
        if (size(x,1) > huge(0)/2) return
        if (.not. ieee_is_finite(confidence_level)) return
        if (confidence_level <= 0.0_dp .or. confidence_level >= 1.0_dp) return
        if (method_code < 0 .or. method_code > 2) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x))) return
        end if
        trial = state
        allocate(statistic(ns))
        statistic = quiet_nan(0.0_dp)
        allocate(standard_error(ns))
        standard_error = quiet_nan(0.0_dp)
        allocate(confidence_low(ns))
        confidence_low = quiet_nan(0.0_dp)
        allocate(confidence_high(ns))
        confidence_high = quiet_nan(0.0_dp)
        allocate(count(ns))
        count = 0
        allocate(native_status(ns))
        native_status = 1
        allocate(distribution(n_resamples,ns))
        distribution = quiet_nan(0.0_dp)
        do i=1,ns
            a = clean_sample(x(:,i),nan_policy)
            if (any(.not. ieee_is_finite(a))) cycle
            r = bootstrap(a, one_statistic, trial, n_resamples, &
                confidence_level, alternative_name(alternative_code), trim(method_name(method_code)))
            m = r%n_resamples
            if (m == 0) cycle
            if (m < 0 .or. m > n_resamples) then
                status = 3
                return
            end if
            if (.not. allocated(r%bootstrap_distribution)) then
                status = 3
                return
            end if
            if (size(r%bootstrap_distribution) /= m) then
                status = 3
                return
            end if
            statistic(i) = r%statistic
            standard_error(i) = r%standard_error
            confidence_low(i) = r%confidence_low
            confidence_high(i) = r%confidence_high
            count(i) = m
            native_status(i) = 0
            distribution(1:m,i) = r%bootstrap_distribution
        end do
        state = trial
        status = 0
    contains
        pure function one_statistic(sample) result(value)
            real(dp), intent(in) :: sample(:) !! observations; unrestricted length; empty gives NaN
            real(dp) :: value
            value = evaluate_statistic(sample,statistic_code)
        end function one_statistic
    end subroutine slices_bootstrap_one

    subroutine slices_bootstrap_two( &
        x, y, state, statistic_code, n_resamples, alternative_code, &
        confidence_level, method_code, paired, nan_policy, statistic, standard_error, &
        confidence_low, confidence_high, count, native_status, distribution, status)
        !! Native bootstrap by independent columns; columns visit in increasing order.
        !! n_draws=n_resamples; output capacity includes NaN padding after count.
        !! Paired sampling/permutations require n_x=n_y; omission is joint for pairs.
        !! @dimension n_x = size(x,1)
        !! @require n_x >= 0
        !! @dimension n_y = size(y,1)
        !! @require n_y >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        !! @dimension n_draws = size(distribution,1)
        !! @require n_draws >= 1
        real(dp), intent(in) :: x(:, :) !! shape (n_x,n_slices); first observation columns
        real(dp), intent(in) :: y(:, :) !! shape (n_y,n_slices); second observation columns
        type(rng_state), intent(inout) :: state !! explicit RNG state; committed after successful transport
        integer, intent(in) :: statistic_code !! 0 mean; 1 median; 2 sample SD; 3 sample variance; two-sample differences
        integer, intent(in) :: n_resamples !! replicates, 2 through INT_MAX/2
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        real(dp), intent(in) :: confidence_level !! confidence level strictly between 0 and 1
        integer, intent(in) :: method_code !! 0 BCa; 1 percentile; 2 basic
        integer, intent(in) :: paired !! 0 independent; 1 paired observations
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); observed native statistic
        real(dp), allocatable, intent(out) :: standard_error(:) !! shape (n_slices); sample SD of bootstrap replicates
        real(dp), allocatable, intent(out) :: confidence_low(:) !! shape (n_slices); lower confidence endpoint
        real(dp), allocatable, intent(out) :: confidence_high(:) !! shape (n_slices); upper confidence endpoint
        integer, allocatable, intent(out) :: count(:) !! shape (n_slices); actual replicate count; zero for numerical failure
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 valid; 1 undefined numerical result
        real(dp), allocatable, intent(out) :: distribution(:, :) !! shape (n_draws,n_slices); replicates; unused capacity is NaN
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch; 4 invalid RNG
        type(bootstrap_result) :: r
        type(rng_state) :: trial
        integer :: i, ns, m
        real(dp), allocatable :: a(:), b(:)
        logical :: joint

        status = 1
        if (n_resamples < 2 .or. n_resamples > huge(0)/2) return
        if (alternative_code < 0 .or. alternative_code > 2) return
        ns = size(x,2)
        if (int(n_resamples,int64)*int(ns,int64) > int(huge(0),int64)) return
        if (nan_policy < 0 .or. nan_policy > 2) return
        if (statistic_code < 0 .or. statistic_code > 3) return
        if (size(x,1) > huge(0)/2) return
        if (size(y,2) /= ns .or. size(y,1) > huge(0)/2-size(x,1)) return
        if (.not. ieee_is_finite(confidence_level)) return
        if (confidence_level <= 0.0_dp .or. confidence_level >= 1.0_dp) return
        if (method_code < 0 .or. method_code > 2) return
        if (paired < 0 .or. paired > 1) return
        joint = paired == 1
        if (joint .and. size(x,1) /= size(y,1)) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x))) return
            if (any(ieee_is_nan(y))) return
        end if
        trial = state
        allocate(statistic(ns))
        statistic = quiet_nan(0.0_dp)
        allocate(standard_error(ns))
        standard_error = quiet_nan(0.0_dp)
        allocate(confidence_low(ns))
        confidence_low = quiet_nan(0.0_dp)
        allocate(confidence_high(ns))
        confidence_high = quiet_nan(0.0_dp)
        allocate(count(ns))
        count = 0
        allocate(native_status(ns))
        native_status = 1
        allocate(distribution(n_resamples,ns))
        distribution = quiet_nan(0.0_dp)
        do i=1,ns
            call clean_pair(x(:,i),y(:,i),joint,nan_policy,a,b)
            if (any(.not. ieee_is_finite(a))) cycle
            if (any(.not. ieee_is_finite(b))) cycle
            r = bootstrap(a, b, two_statistic, trial, n_resamples, &
                confidence_level, alternative_name(alternative_code), trim(method_name(method_code)), paired=joint)
            m = r%n_resamples
            if (m == 0) cycle
            if (m < 0 .or. m > n_resamples) then
                status = 3
                return
            end if
            if (.not. allocated(r%bootstrap_distribution)) then
                status = 3
                return
            end if
            if (size(r%bootstrap_distribution) /= m) then
                status = 3
                return
            end if
            statistic(i) = r%statistic
            standard_error(i) = r%standard_error
            confidence_low(i) = r%confidence_low
            confidence_high(i) = r%confidence_high
            count(i) = m
            native_status(i) = 0
            distribution(1:m,i) = r%bootstrap_distribution
        end do
        state = trial
        status = 0
    contains
        pure function two_statistic(first,second) result(value)
            !! nx=size(first)>=0, ny=size(second)>=0; lengths are independent.
            real(dp), intent(in) :: first(:) !! first sample; empty input gives NaN
            real(dp), intent(in) :: second(:) !! second sample; empty input gives NaN
            real(dp) :: value
            value = evaluate_statistic(first,statistic_code)-evaluate_statistic(second,statistic_code)
        end function two_statistic
    end subroutine slices_bootstrap_two

    subroutine slices_permutation_test( &
        x, y, state, statistic_code, n_resamples, alternative_code, &
        permutation_code, nan_policy, statistic, pvalue, count, native_status, &
        exact, distribution, status)
        !! Native permutation by independent columns; columns visit in increasing order.
        !! n_draws=n_resamples; output capacity includes NaN padding after count.
        !! Paired sampling/permutations require n_x=n_y; omission is joint for pairs.
        !! @dimension n_x = size(x,1)
        !! @require n_x >= 0
        !! @dimension n_y = size(y,1)
        !! @require n_y >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        !! @dimension n_draws = size(distribution,1)
        !! @require n_draws >= 1
        real(dp), intent(in) :: x(:, :) !! shape (n_x,n_slices); first observation columns
        real(dp), intent(in) :: y(:, :) !! shape (n_y,n_slices); second observation columns
        type(rng_state), intent(inout) :: state !! explicit RNG state; committed after successful transport
        integer, intent(in) :: statistic_code !! 0 mean; 1 median; 2 sample SD; 3 sample variance; two-sample differences
        integer, intent(in) :: n_resamples !! replicates, 1 through INT_MAX/2
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: permutation_code !! 0 independent; 1 samples; 2 pairings
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); observed native statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native permutation or plus-one Monte Carlo p-value
        integer, allocatable, intent(out) :: count(:) !! shape (n_slices); actual replicate count; zero for numerical failure
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 valid; 1 undefined numerical result
        integer, allocatable, intent(out) :: exact(:) !! shape (n_slices); 1 exact enumeration; 0 randomized or invalid
        real(dp), allocatable, intent(out) :: distribution(:, :) !! shape (n_draws,n_slices); replicates; unused capacity is NaN
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch; 4 invalid RNG
        type(permutation_test_result) :: r
        type(rng_state) :: trial
        integer :: i, ns, m
        real(dp), allocatable :: a(:), b(:)
        logical :: joint

        status = 1
        if (n_resamples < 1 .or. n_resamples > huge(0)/2) return
        if (alternative_code < 0 .or. alternative_code > 2) return
        ns = size(x,2)
        if (int(n_resamples,int64)*int(ns,int64) > int(huge(0),int64)) return
        if (nan_policy < 0 .or. nan_policy > 2) return
        if (statistic_code < 0 .or. statistic_code > 3) return
        if (size(x,1) > huge(0)/2) return
        if (size(y,2) /= ns .or. size(y,1) > huge(0)/2-size(x,1)) return
        if (permutation_code < 0 .or. permutation_code > 2) return
        joint = permutation_code /= 0
        if (joint .and. size(x,1) /= size(y,1)) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x))) return
            if (any(ieee_is_nan(y))) return
        end if
        trial = state
        allocate(statistic(ns))
        statistic = quiet_nan(0.0_dp)
        allocate(pvalue(ns))
        pvalue = quiet_nan(0.0_dp)
        allocate(count(ns))
        count = 0
        allocate(native_status(ns))
        native_status = 1
        allocate(exact(ns))
        exact = 0
        allocate(distribution(n_resamples,ns))
        distribution = quiet_nan(0.0_dp)
        do i=1,ns
            call clean_pair(x(:,i),y(:,i),joint,nan_policy,a,b)
            if (any(.not. ieee_is_finite(a))) cycle
            if (any(.not. ieee_is_finite(b))) cycle
            r = permutation_test(a,b,two_statistic,trial,n_resamples,alternative_name(alternative_code), &
                trim(permutation_name(permutation_code)))
            m = r%n_resamples
            if (m == 0) cycle
            if (m < 0 .or. m > n_resamples) then
                status = 3
                return
            end if
            if (.not. allocated(r%null_distribution)) then
                status = 3
                return
            end if
            if (size(r%null_distribution) /= m) then
                status = 3
                return
            end if
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            count(i) = m
            native_status(i) = 0
            exact(i) = merge(1,0,r%exact)
            distribution(1:m,i) = r%null_distribution
        end do
        state = trial
        status = 0
    contains
        pure function two_statistic(first,second) result(value)
            !! nx=size(first)>=0, ny=size(second)>=0; lengths are independent.
            real(dp), intent(in) :: first(:) !! first sample; empty input gives NaN
            real(dp), intent(in) :: second(:) !! second sample; empty input gives NaN
            real(dp) :: value
            value = evaluate_statistic(first,statistic_code)-evaluate_statistic(second,statistic_code)
        end function two_statistic
    end subroutine slices_permutation_test

    subroutine slices_monte_carlo_one( &
        x, state, statistic_code, n_resamples, alternative_code, generator_code, &
        loc, scale, nan_policy, statistic, pvalue, count, &
        native_status, distribution, status)
        !! Native monte by independent columns; columns visit in increasing order.
        !! n_draws=n_resamples; output capacity includes NaN padding after count.
        !! @dimension n_x = size(x,1)
        !! @require n_x >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        !! @dimension n_draws = size(distribution,1)
        !! @require n_draws >= 1
        real(dp), intent(in) :: x(:, :) !! shape (n_x,n_slices); first observation columns
        type(rng_state), intent(inout) :: state !! explicit RNG state; committed after successful transport
        integer, intent(in) :: statistic_code !! 0 mean; 1 median; 2 sample SD; 3 sample variance; two-sample differences
        integer, intent(in) :: n_resamples !! replicates, 1 through INT_MAX/2
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: generator_code !! 0 norm; 1 expon; 2 uniform
        real(dp), intent(in) :: loc !! finite generator location
        real(dp), intent(in) :: scale !! finite positive generator scale
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); observed native statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native permutation or plus-one Monte Carlo p-value
        integer, allocatable, intent(out) :: count(:) !! shape (n_slices); actual replicate count; zero for numerical failure
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 valid; 1 undefined numerical result
        real(dp), allocatable, intent(out) :: distribution(:, :) !! shape (n_draws,n_slices); replicates; unused capacity is NaN
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch; 4 invalid RNG
        type(monte_carlo_test_result) :: r
        type(rng_state) :: trial
        integer :: i, ns, m
        real(dp), allocatable :: a(:), b(:)

        status = 1
        if (n_resamples < 1 .or. n_resamples > huge(0)/2) return
        if (alternative_code < 0 .or. alternative_code > 2) return
        ns = size(x,2)
        if (int(n_resamples,int64)*int(ns,int64) > int(huge(0),int64)) return
        if (nan_policy < 0 .or. nan_policy > 2) return
        if (statistic_code < 0 .or. statistic_code > 3) return
        if (size(x,1) > huge(0)/2) return
        if (generator_code < 0 .or. generator_code > 2) return
        if (.not. valid_generator(loc,scale)) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x))) return
        end if
        trial = state
        allocate(statistic(ns))
        statistic = quiet_nan(0.0_dp)
        allocate(pvalue(ns))
        pvalue = quiet_nan(0.0_dp)
        allocate(count(ns))
        count = 0
        allocate(native_status(ns))
        native_status = 1
        allocate(distribution(n_resamples,ns))
        distribution = quiet_nan(0.0_dp)
        do i=1,ns
            a = clean_sample(x(:,i),nan_policy)
            if (any(.not. ieee_is_finite(a))) cycle
            r = monte_carlo_test(a,generate_x,one_statistic,trial,n_resamples,alternative_name(alternative_code))
            m = r%n_resamples
            if (m == 0) cycle
            if (m < 0 .or. m > n_resamples) then
                status = 3
                return
            end if
            if (.not. allocated(r%null_distribution)) then
                status = 3
                return
            end if
            if (size(r%null_distribution) /= m) then
                status = 3
                return
            end if
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            count(i) = m
            native_status(i) = 0
            distribution(1:m,i) = r%null_distribution
        end do
        state = trial
        status = 0
    contains
        pure function one_statistic(sample) result(value)
            real(dp), intent(in) :: sample(:) !! observations; unrestricted length; empty gives NaN
            real(dp) :: value
            value = evaluate_statistic(sample,statistic_code)
        end function one_statistic
        subroutine generate_x(stream,sample)
            type(rng_state), intent(inout) :: stream !! explicit stream advanced by generated observations
            real(dp), intent(out) :: sample(:) !! requested generator output; unrestricted length
            call generate_sample(stream,sample,generator_code,loc,scale)
        end subroutine generate_x
    end subroutine slices_monte_carlo_one

    subroutine slices_monte_carlo_two( &
        x, y, state, statistic_code, n_resamples, alternative_code, &
        generator_code, loc, scale, generator_y_code, loc_y, scale_y, &
        nan_policy, statistic, pvalue, count, native_status, distribution, &
        status)
        !! Native monte by independent columns; columns visit in increasing order.
        !! n_draws=n_resamples; output capacity includes NaN padding after count.
        !! Paired sampling/permutations require n_x=n_y; omission is joint for pairs.
        !! @dimension n_x = size(x,1)
        !! @require n_x >= 0
        !! @dimension n_y = size(y,1)
        !! @require n_y >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        !! @dimension n_draws = size(distribution,1)
        !! @require n_draws >= 1
        real(dp), intent(in) :: x(:, :) !! shape (n_x,n_slices); first observation columns
        real(dp), intent(in) :: y(:, :) !! shape (n_y,n_slices); second observation columns
        type(rng_state), intent(inout) :: state !! explicit RNG state; committed after successful transport
        integer, intent(in) :: statistic_code !! 0 mean; 1 median; 2 sample SD; 3 sample variance; two-sample differences
        integer, intent(in) :: n_resamples !! replicates, 1 through INT_MAX/2
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: generator_code !! 0 norm; 1 expon; 2 uniform
        real(dp), intent(in) :: loc !! finite generator location
        real(dp), intent(in) :: scale !! finite positive generator scale
        integer, intent(in) :: generator_y_code !! second family: 0 norm; 1 expon; 2 uniform
        real(dp), intent(in) :: loc_y !! finite second generator location
        real(dp), intent(in) :: scale_y !! finite positive second generator scale
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); observed native statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native permutation or plus-one Monte Carlo p-value
        integer, allocatable, intent(out) :: count(:) !! shape (n_slices); actual replicate count; zero for numerical failure
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 valid; 1 undefined numerical result
        real(dp), allocatable, intent(out) :: distribution(:, :) !! shape (n_draws,n_slices); replicates; unused capacity is NaN
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch; 4 invalid RNG
        type(monte_carlo_test_result) :: r
        type(rng_state) :: trial
        integer :: i, ns, m
        real(dp), allocatable :: a(:), b(:)
        logical :: joint

        status = 1
        if (n_resamples < 1 .or. n_resamples > huge(0)/2) return
        if (alternative_code < 0 .or. alternative_code > 2) return
        ns = size(x,2)
        if (int(n_resamples,int64)*int(ns,int64) > int(huge(0),int64)) return
        if (nan_policy < 0 .or. nan_policy > 2) return
        if (statistic_code < 0 .or. statistic_code > 3) return
        if (size(x,1) > huge(0)/2) return
        if (size(y,2) /= ns .or. size(y,1) > huge(0)/2-size(x,1)) return
        joint = .false.
        if (joint .and. size(x,1) /= size(y,1)) return
        if (generator_code < 0 .or. generator_code > 2) return
        if (generator_y_code < 0 .or. generator_y_code > 2) return
        if (.not. valid_generator(loc,scale)) return
        if (.not. valid_generator(loc_y,scale_y)) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x))) return
            if (any(ieee_is_nan(y))) return
        end if
        trial = state
        allocate(statistic(ns))
        statistic = quiet_nan(0.0_dp)
        allocate(pvalue(ns))
        pvalue = quiet_nan(0.0_dp)
        allocate(count(ns))
        count = 0
        allocate(native_status(ns))
        native_status = 1
        allocate(distribution(n_resamples,ns))
        distribution = quiet_nan(0.0_dp)
        do i=1,ns
            call clean_pair(x(:,i),y(:,i),.false.,nan_policy,a,b)
            if (any(.not. ieee_is_finite(a))) cycle
            if (any(.not. ieee_is_finite(b))) cycle
            r = monte_carlo_test(a,b,generate_x,generate_y,two_statistic,trial,n_resamples,alternative_name(alternative_code))
            m = r%n_resamples
            if (m == 0) cycle
            if (m < 0 .or. m > n_resamples) then
                status = 3
                return
            end if
            if (.not. allocated(r%null_distribution)) then
                status = 3
                return
            end if
            if (size(r%null_distribution) /= m) then
                status = 3
                return
            end if
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            count(i) = m
            native_status(i) = 0
            distribution(1:m,i) = r%null_distribution
        end do
        state = trial
        status = 0
    contains
        pure function two_statistic(first,second) result(value)
            !! nx=size(first)>=0, ny=size(second)>=0; lengths are independent.
            real(dp), intent(in) :: first(:) !! first sample; empty input gives NaN
            real(dp), intent(in) :: second(:) !! second sample; empty input gives NaN
            real(dp) :: value
            value = evaluate_statistic(first,statistic_code)-evaluate_statistic(second,statistic_code)
        end function two_statistic
        subroutine generate_x(stream,sample)
            type(rng_state), intent(inout) :: stream !! explicit stream advanced by generated observations
            real(dp), intent(out) :: sample(:) !! requested generator output; unrestricted length
            call generate_sample(stream,sample,generator_code,loc,scale)
        end subroutine generate_x
        subroutine generate_y(stream,sample)
            type(rng_state), intent(inout) :: stream !! explicit stream advanced by generated observations
            real(dp), intent(out) :: sample(:) !! requested generator output; unrestricted length
            call generate_sample(stream,sample,generator_y_code,loc_y,scale_y)
        end subroutine generate_y
    end subroutine slices_monte_carlo_two

    subroutine slices_power_one( &
        loc, scale, state, n_resamples, alternative_code, generator_code, &
        n_observations, popmean, significance, power, count, native_status, &
        distribution, status)
        !! Native power by independent columns; columns visit in increasing order.
        !! n_draws=n_resamples; output capacity includes NaN padding after count.
        !! @dimension n_slices = size(loc)
        !! @require n_slices >= 0
        !! @dimension n_draws = size(distribution,1)
        !! @require n_draws >= 1
        real(dp), intent(in) :: loc(:) !! shape (n_slices); finite generator location
        real(dp), intent(in) :: scale(:) !! shape (n_slices); finite positive generator scale
        type(rng_state), intent(inout) :: state !! explicit RNG state; committed after successful transport
        integer, intent(in) :: n_resamples !! replicates, 1 through INT_MAX/2
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: generator_code !! 0 norm; 1 expon; 2 uniform
        integer, intent(in) :: n_observations !! first simulated sample size, at least 2
        real(dp), intent(in) :: popmean !! finite null population mean for the one-sample t test
        real(dp), intent(in) :: significance !! rejection threshold in [0,1]; native test uses strict p < significance
        real(dp), allocatable, intent(out) :: power(:) !! shape (n_slices); fraction with p < significance
        integer, allocatable, intent(out) :: count(:) !! shape (n_slices); actual replicate count; zero for numerical failure
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 valid; 1 undefined numerical result
        real(dp), allocatable, intent(out) :: distribution(:, :) !! shape (n_draws,n_slices); replicates; unused capacity is NaN
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch; 4 invalid RNG
        type(power_result) :: r
        type(rng_state) :: trial
        integer :: i, ns, m

        status = 1
        if (n_resamples < 1 .or. n_resamples > huge(0)/2) return
        if (alternative_code < 0 .or. alternative_code > 2) return
        ns = size(loc)
        if (int(n_resamples,int64)*int(ns,int64) > int(huge(0),int64)) return
        if (size(scale) /= ns) return
        if (generator_code < 0 .or. generator_code > 2) return
        if (any(.not. ieee_is_finite(loc)) .or. any(.not. ieee_is_finite(scale))) return
        if (any(scale <= 0.0_dp)) return
        if (n_observations < 2 .or. n_observations > huge(0)/2) return
        if (.not. ieee_is_finite(significance)) return
        if (significance < 0.0_dp .or. significance > 1.0_dp) return
        if (.not. ieee_is_finite(popmean)) return
        trial = state
        allocate(power(ns))
        power = quiet_nan(0.0_dp)
        allocate(count(ns))
        count = 0
        allocate(native_status(ns))
        native_status = 1
        allocate(distribution(n_resamples,ns))
        distribution = quiet_nan(0.0_dp)
        do i=1,ns
            r = native_power(generate_x,one_pvalue,n_observations, &
                trial,significance,n_resamples)
            m = r%n_resamples
            if (m == 0) cycle
            if (m < 0 .or. m > n_resamples) then
                status = 3
                return
            end if
            if (.not. allocated(r%pvalues)) then
                status = 3
                return
            end if
            if (size(r%pvalues) /= m) then
                status = 3
                return
            end if
            power(i) = r%power
            count(i) = m
            native_status(i) = 0
            distribution(1:m,i) = r%pvalues
        end do
        state = trial
        status = 0
    contains
        subroutine generate_x(stream,sample)
            type(rng_state), intent(inout) :: stream !! explicit stream advanced by generated observations
            real(dp), intent(out) :: sample(:) !! requested generator output; unrestricted length
            call generate_sample(stream,sample,generator_code,loc(i),scale(i))
        end subroutine generate_x
        pure function one_pvalue(sample) result(value)
            !! n=size(sample)>=2.
            real(dp), intent(in) :: sample(:) !! shape (n); simulated sample; at least two observations
            real(dp) :: value
            type(ttest_result) :: t
            t = ttest_1samp(sample,popmean,alternative_name(alternative_code))
            value = t%pvalue
        end function one_pvalue
    end subroutine slices_power_one

    subroutine slices_power_two( &
        loc, scale, loc_y, scale_y, state, n_resamples, &
        alternative_code, generator_code, generator_y_code, n_observations, n_observations_y, test_code, &
        significance, power, count, native_status, distribution, status)
        !! Native power by independent columns; columns visit in increasing order.
        !! n_draws=n_resamples; output capacity includes NaN padding after count.
        !! @dimension n_slices = size(loc)
        !! @require n_slices >= 0
        !! @dimension n_draws = size(distribution,1)
        !! @require n_draws >= 1
        real(dp), intent(in) :: loc(:) !! shape (n_slices); finite generator location
        real(dp), intent(in) :: scale(:) !! shape (n_slices); finite positive generator scale
        real(dp), intent(in) :: loc_y(:) !! shape (n_slices); finite second generator location
        real(dp), intent(in) :: scale_y(:) !! shape (n_slices); finite positive second generator scale
        type(rng_state), intent(inout) :: state !! explicit RNG state; committed after successful transport
        integer, intent(in) :: n_resamples !! replicates, 1 through INT_MAX/2
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: generator_code !! 0 norm; 1 expon; 2 uniform
        integer, intent(in) :: generator_y_code !! second family: 0 norm; 1 expon; 2 uniform
        integer, intent(in) :: n_observations !! first simulated sample size, at least 2
        integer, intent(in) :: n_observations_y !! second simulated sample size, at least 2
        integer, intent(in) :: test_code !! 0 pooled t; 1 Welch t; 2 paired t
        real(dp), intent(in) :: significance !! rejection threshold in [0,1]; native test uses strict p < significance
        real(dp), allocatable, intent(out) :: power(:) !! shape (n_slices); fraction with p < significance
        integer, allocatable, intent(out) :: count(:) !! shape (n_slices); actual replicate count; zero for numerical failure
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 valid; 1 undefined numerical result
        real(dp), allocatable, intent(out) :: distribution(:, :) !! shape (n_draws,n_slices); replicates; unused capacity is NaN
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch; 4 invalid RNG
        type(power_result) :: r
        type(rng_state) :: trial
        integer :: i, ns, m

        status = 1
        if (n_resamples < 1 .or. n_resamples > huge(0)/2) return
        if (alternative_code < 0 .or. alternative_code > 2) return
        ns = size(loc)
        if (int(n_resamples,int64)*int(ns,int64) > int(huge(0),int64)) return
        if (size(scale) /= ns) return
        if (size(loc_y) /= ns .or. size(scale_y) /= ns) return
        if (generator_code < 0 .or. generator_code > 2) return
        if (generator_y_code < 0 .or. generator_y_code > 2) return
        if (any(.not. ieee_is_finite(loc)) .or. any(.not. ieee_is_finite(scale))) return
        if (any(scale <= 0.0_dp)) return
        if (any(.not. ieee_is_finite(loc_y)) .or. any(.not. ieee_is_finite(scale_y))) return
        if (any(scale_y <= 0.0_dp)) return
        if (n_observations < 2 .or. n_observations > huge(0)/2) return
        if (.not. ieee_is_finite(significance)) return
        if (significance < 0.0_dp .or. significance > 1.0_dp) return
        if (n_observations_y < 2 .or. n_observations_y > huge(0)/2-n_observations) return
        if (test_code < 0 .or. test_code > 2) return
        if (test_code == 2 .and. n_observations /= n_observations_y) return
        trial = state
        allocate(power(ns))
        power = quiet_nan(0.0_dp)
        allocate(count(ns))
        count = 0
        allocate(native_status(ns))
        native_status = 1
        allocate(distribution(n_resamples,ns))
        distribution = quiet_nan(0.0_dp)
        do i=1,ns
            r = native_power(generate_x,generate_y,two_pvalue,n_observations,n_observations_y, &
                trial,significance,n_resamples)
            m = r%n_resamples
            if (m == 0) cycle
            if (m < 0 .or. m > n_resamples) then
                status = 3
                return
            end if
            if (.not. allocated(r%pvalues)) then
                status = 3
                return
            end if
            if (size(r%pvalues) /= m) then
                status = 3
                return
            end if
            power(i) = r%power
            count(i) = m
            native_status(i) = 0
            distribution(1:m,i) = r%pvalues
        end do
        state = trial
        status = 0
    contains
        subroutine generate_x(stream,sample)
            type(rng_state), intent(inout) :: stream !! explicit stream advanced by generated observations
            real(dp), intent(out) :: sample(:) !! requested generator output; unrestricted length
            call generate_sample(stream,sample,generator_code,loc(i),scale(i))
        end subroutine generate_x
        subroutine generate_y(stream,sample)
            type(rng_state), intent(inout) :: stream !! explicit stream advanced by generated observations
            real(dp), intent(out) :: sample(:) !! requested generator output; unrestricted length
            call generate_sample(stream,sample,generator_y_code,loc_y(i),scale_y(i))
        end subroutine generate_y
        pure function two_pvalue(first,second) result(value)
            !! nx=size(first)>=2, ny=size(second)>=2; paired test requires nx=ny.
            real(dp), intent(in) :: first(:) !! shape (nx); first simulated sample
            real(dp), intent(in) :: second(:) !! shape (ny); second simulated sample
            real(dp) :: value
            type(ttest_result) :: t
            if (test_code == 2) then
                t = ttest_rel(first,second,alternative_name(alternative_code))
            else
                t = ttest_ind(first,second,test_code == 0,alternative_name(alternative_code))
            end if
            value = t%pvalue
        end function two_pvalue
    end subroutine slices_power_two

    recursive pure function evaluate_statistic(sample,code) result(value)
        real(dp), intent(in) :: sample(:) !! unrestricted observation length; empty gives NaN
        integer, intent(in) :: code !! 0 mean; 1 median; 2 sample SD; 3 sample variance
        real(dp) :: value
        value = quiet_nan(0.0_dp)
        select case (code)
        case (0)
            value = mean(sample)
        case (1)
            value = quantile(sample,0.5_dp)
        case (2)
            value = standard_deviation(sample)
        case (3)
            value = variance(sample)
        end select
    end function evaluate_statistic

    function clean_sample(sample,policy) result(cleaned)
        real(dp), intent(in) :: sample(:) !! unrestricted observation length
        integer, intent(in) :: policy !! 0 propagate; 1 omit; 2 previously checked rejection
        real(dp), allocatable :: cleaned(:)
        cleaned = sample
        if (policy == 1) cleaned = pack(sample,.not. ieee_is_nan(sample))
    end function clean_sample

    subroutine clean_pair(x,y,joint,policy,a,b)
        !! nx=size(x)>=0, ny=size(y)>=0; joint requires nx=ny.
        !! na=size(a)<=nx, nb=size(b)<=ny; na=nb when joint is true.
        real(dp), intent(in) :: x(:) !! shape (nx); first original sample
        real(dp), intent(in) :: y(:) !! shape (ny); second original sample
        logical, intent(in) :: joint !! jointly omit paired observations
        integer, intent(in) :: policy !! 0 propagate; 1 omit; 2 previously checked rejection
        real(dp), allocatable, intent(out) :: a(:) !! shape (na); retained first sample
        real(dp), allocatable, intent(out) :: b(:) !! shape (nb); retained second sample
        logical, allocatable :: keep(:)
        if (joint .and. policy == 1) then
            keep = .not. (ieee_is_nan(x) .or. ieee_is_nan(y))
            a = pack(x,keep)
            b = pack(y,keep)
        else
            a = clean_sample(x,policy)
            b = clean_sample(y,policy)
        end if
    end subroutine clean_pair

    recursive subroutine generate_sample(state,sample,code,loc,scale)
        type(rng_state), intent(inout) :: state !! explicit stream; one uniform draw per output
        real(dp), intent(out) :: sample(:) !! requested generator output; unrestricted length
        integer, intent(in) :: code !! 0 norm; 1 expon; 2 uniform
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer :: j
        real(dp) :: u
        do j=1,size(sample)
            u = rng_uniform(state)
            select case (code)
            case (0)
                sample(j) = normal_ppf(u,loc,scale)
            case (1)
                sample(j) = exponential_ppf(u,loc,scale)
            case (2)
                sample(j) = uniform_ppf(u,loc,scale)
            end select
        end do
    end subroutine generate_sample

    pure function valid_generator(loc,scale) result(valid)
        real(dp), intent(in) :: loc !! candidate location
        real(dp), intent(in) :: scale !! candidate scale
        logical :: valid
        valid = ieee_is_finite(loc) .and. ieee_is_finite(scale) .and. scale > 0.0_dp
    end function valid_generator

    pure function alternative_name(code) result(name)
        integer, intent(in) :: code !! validated alternative enumeration
        character(len=9) :: name
        name = 'two-sided'
        if (code == 1) name = 'less'
        if (code == 2) name = 'greater'
    end function alternative_name

    pure function method_name(code) result(name)
        integer, intent(in) :: code !! validated bootstrap method enumeration
        character(len=10) :: name
        name = 'bca'
        if (code == 1) name = 'percentile'
        if (code == 2) name = 'basic'
    end function method_name

    pure function permutation_name(code) result(name)
        integer, intent(in) :: code !! validated permutation enumeration
        character(len=11) :: name
        name = 'independent'
        if (code == 1) name = 'samples'
        if (code == 2) name = 'pairings'
    end function permutation_name
end module scifort_resampling_bridge
