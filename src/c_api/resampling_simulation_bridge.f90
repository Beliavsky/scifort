! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_resampling_simulation_bridge
    use, intrinsic :: iso_fortran_env, only : int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_random, only : rng_state
    use scifort_resampling, only : monte_carlo_test, native_power => power, &
        monte_carlo_test_result, power_result
    implicit none
    private
    public :: simulation_monte_carlo_one, simulation_monte_carlo_two
    public :: simulation_power_one, simulation_power_two
    abstract interface
        pure function callback_one(sample) result(value)
            import dp
            implicit none
            real(dp), intent(in) :: sample(:) !! observations; unrestricted length
            real(dp) :: value
        end function
        pure function callback_two(x,y) result(value)
            import dp
            implicit none
            real(dp), intent(in) :: x(:) !! first observations; unrestricted length
            real(dp), intent(in) :: y(:) !! independent second observations; unrestricted length
            real(dp) :: value
        end function
        subroutine callback_generator(state,sample)
            import dp, rng_state
            implicit none
            type(rng_state), intent(inout) :: state !! explicit stream advanced by generated observations
            real(dp), intent(out) :: sample(:) !! generated observations; unrestricted length
        end subroutine
    end interface
contains

    recursive subroutine simulation_monte_carlo_one( &
        x, state, stat_func, n_resamples, alternative_code, rvs, &
        nan_policy, statistic, pvalue, count, &
        native_status, distribution, status)
        !! Custom-callback Monte Carlo by independent columns; columns visit in increasing order.
        !! C adapter adds statuses 4 (invalid RNG) and 5 (callback failure).
        !! n_draws=n_resamples; output capacity includes NaN padding after count.
        !! @dimension n_x = size(x,1)
        !! @require n_x >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        !! @dimension n_draws = size(distribution,1)
        !! @require n_draws >= 1
        real(dp), intent(in) :: x(:, :) !! shape (n_x,n_slices); first observation columns
        procedure(callback_generator) :: rvs !! first sample generator
        type(rng_state), intent(inout) :: state !! explicit RNG state; committed after successful transport
        procedure(callback_one) :: stat_func !! custom scalar statistic
        integer, intent(in) :: n_resamples !! replicates, 1 through INT_MAX/2
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater

        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); observed native statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); plus-one p-value
        integer, allocatable, intent(out) :: count(:) !! shape (n_slices); actual draws; zero on failure
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 valid; 1 undefined
        real(dp), allocatable, intent(out) :: distribution(:, :) !! shape (n_draws,n_slices); padded replicates
        integer, intent(out) :: status !! 0 success; 1 invalid; 2 NaN; 3 result mismatch
        type(monte_carlo_test_result) :: r
        type(rng_state) :: trial
        integer :: i, ns, m
        real(dp), allocatable :: a(:)

        status = 1
        if (n_resamples < 1 .or. n_resamples > huge(0)/2) return
        if (alternative_code < 0 .or. alternative_code > 2) return
        ns = size(x,2)
        if (int(n_resamples,int64)*int(ns,int64) > int(huge(0),int64)) return
        if (nan_policy < 0 .or. nan_policy > 2) return
        if (size(x,1) > huge(0)/2) return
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
            r = monte_carlo_test(a,rvs,stat_func,trial,n_resamples,alternative_name(alternative_code))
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
    end subroutine simulation_monte_carlo_one

    recursive subroutine simulation_monte_carlo_two( &
        x, y, state, stat_func, n_resamples, alternative_code, &
        rvs, rvs_y, &
        nan_policy, statistic, pvalue, count, native_status, distribution, &
        status)
        !! Custom-callback Monte Carlo by independent columns; columns visit in increasing order.
        !! C adapter adds statuses 4 (invalid RNG) and 5 (callback failure).
        !! n_draws=n_resamples; output capacity includes NaN padding after count.
        !! Sample lengths are independent; NaN omission is separate for each sample.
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
        procedure(callback_generator) :: rvs !! first sample generator
        procedure(callback_generator) :: rvs_y !! second sample generator
        type(rng_state), intent(inout) :: state !! explicit RNG state; committed after successful transport
        procedure(callback_two) :: stat_func !! custom scalar statistic
        integer, intent(in) :: n_resamples !! replicates, 1 through INT_MAX/2
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater

        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); observed native statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); plus-one p-value
        integer, allocatable, intent(out) :: count(:) !! shape (n_slices); actual draws; zero on failure
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 valid; 1 undefined
        real(dp), allocatable, intent(out) :: distribution(:, :) !! shape (n_draws,n_slices); padded replicates
        integer, intent(out) :: status !! 0 success; 1 invalid; 2 NaN; 3 result mismatch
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
        if (size(x,1) > huge(0)/2) return
        if (size(y,2) /= ns .or. size(y,1) > huge(0)/2-size(x,1)) return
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
            a = clean_sample(x(:,i),nan_policy)
            b = clean_sample(y(:,i),nan_policy)
            r = monte_carlo_test(a,b,rvs,rvs_y,stat_func,trial,n_resamples,alternative_name(alternative_code))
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
    end subroutine simulation_monte_carlo_two

    recursive subroutine simulation_power_one( &
        n_observations, state, rvs, test_func, &
        n_resamples, significance, power, count, native_status, distribution, status)
        !! Custom-callback power by independent columns; columns visit in increasing order.
        !! C adapter adds statuses 4 (invalid RNG) and 5 (callback failure).
        !! n_draws=n_resamples; output capacity includes NaN padding after count.
        !! @dimension n_slices = size(n_observations)
        !! @require n_slices >= 0
        !! @dimension n_draws = size(distribution,1)
        !! @require n_draws >= 1
        procedure(callback_generator) :: rvs !! first sample generator
        procedure(callback_one) :: test_func !! custom p-value function
        type(rng_state), intent(inout) :: state !! explicit RNG state; committed after successful transport
        integer, intent(in) :: n_resamples !! replicates, 1 through INT_MAX/2
        integer, intent(in) :: n_observations(:) !! shape (n_slices); first sample sizes, >= 1
        real(dp), intent(in) :: significance !! rejection threshold in [0,1]; native test uses strict p < significance
        real(dp), allocatable, intent(out) :: power(:) !! shape (n_slices); fraction with p < significance
        integer, allocatable, intent(out) :: count(:) !! shape (n_slices); actual draws; zero on failure
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 valid; 1 undefined
        real(dp), allocatable, intent(out) :: distribution(:, :) !! shape (n_draws,n_slices); padded replicates
        integer, intent(out) :: status !! 0 success; 1 invalid; 2 NaN; 3 result mismatch
        type(power_result) :: r
        type(rng_state) :: trial
        integer :: i, ns, m

        status = 1
        if (n_resamples < 1 .or. n_resamples > huge(0)/2) return
        ns = size(n_observations)
        if (int(n_resamples,int64)*int(ns,int64) > int(huge(0),int64)) return
        if (any(n_observations < 1) .or. any(n_observations > huge(0)/2)) return
        if (.not. ieee_is_finite(significance)) return
        if (significance < 0.0_dp .or. significance > 1.0_dp) return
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
            r = native_power(rvs,test_func,n_observations(i), &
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
    end subroutine simulation_power_one

    recursive subroutine simulation_power_two( &
        n_observations, n_observations_y, state, rvs, rvs_y, test_func, &
        n_resamples, significance, power, count, native_status, distribution, status)
        !! Custom-callback power by independent columns; columns visit in increasing order.
        !! C adapter adds statuses 4 (invalid RNG) and 5 (callback failure).
        !! n_draws=n_resamples; output capacity includes NaN padding after count.
        !! @dimension n_slices = size(n_observations)
        !! @require n_slices >= 0
        !! @dimension n_draws = size(distribution,1)
        !! @require n_draws >= 1
        procedure(callback_generator) :: rvs !! first sample generator
        procedure(callback_generator) :: rvs_y !! second sample generator
        procedure(callback_two) :: test_func !! custom p-value function
        type(rng_state), intent(inout) :: state !! explicit RNG state; committed after successful transport
        integer, intent(in) :: n_resamples !! replicates, 1 through INT_MAX/2
        integer, intent(in) :: n_observations(:) !! shape (n_slices); first sample sizes, >= 1
        integer, intent(in) :: n_observations_y(:) !! shape (n_slices); independent second sample sizes, >= 1
        real(dp), intent(in) :: significance !! rejection threshold in [0,1]; native test uses strict p < significance
        real(dp), allocatable, intent(out) :: power(:) !! shape (n_slices); fraction with p < significance
        integer, allocatable, intent(out) :: count(:) !! shape (n_slices); actual draws; zero on failure
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 valid; 1 undefined
        real(dp), allocatable, intent(out) :: distribution(:, :) !! shape (n_draws,n_slices); padded replicates
        integer, intent(out) :: status !! 0 success; 1 invalid; 2 NaN; 3 result mismatch
        type(power_result) :: r
        type(rng_state) :: trial
        integer :: i, ns, m

        status = 1
        if (n_resamples < 1 .or. n_resamples > huge(0)/2) return
        ns = size(n_observations)
        if (int(n_resamples,int64)*int(ns,int64) > int(huge(0),int64)) return
        if (any(n_observations < 1) .or. any(n_observations > huge(0)/2)) return
        if (.not. ieee_is_finite(significance)) return
        if (significance < 0.0_dp .or. significance > 1.0_dp) return
        if (size(n_observations_y) /= ns) return
        if (any(n_observations_y < 1)) return
        if (any(n_observations_y > huge(0)/2-n_observations)) return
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
            r = native_power(rvs,rvs_y,test_func,n_observations(i),n_observations_y(i), &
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
    end subroutine simulation_power_two

    function clean_sample(sample,policy) result(cleaned)
        real(dp), intent(in) :: sample(:) !! unrestricted observation length
        integer, intent(in) :: policy !! 0 propagate; 1 omit; 2 previously checked rejection
        real(dp), allocatable :: cleaned(:)
        cleaned = sample
        if (policy == 1) cleaned = pack(sample,.not. ieee_is_nan(sample))
    end function clean_sample

    pure function alternative_name(code) result(name)
        integer, intent(in) :: code !! validated alternative enumeration
        character(len=9) :: name
        name = 'two-sided'
        if (code == 1) name = 'less'
        if (code == 2) name = 'greater'
    end function alternative_name

end module scifort_resampling_simulation_bridge
