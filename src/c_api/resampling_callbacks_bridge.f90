! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_resampling_callbacks_bridge
    use, intrinsic :: iso_fortran_env, only : int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_random, only : rng_state
    use scifort_resampling, only : bootstrap, bootstrap_percentile, permutation_test, &
        bootstrap_result, permutation_test_result
    implicit none
    private
    public :: callbacks_bootstrap_one, callbacks_bootstrap_two, callbacks_bootstrap_percentile
    public :: callbacks_permutation_test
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
    end interface
contains

    recursive subroutine callbacks_bootstrap_one( &
        x, state, stat_func, n_resamples, alternative_code, confidence_level, &
        method_code, allow_singleton, nan_policy, statistic, standard_error, confidence_low, confidence_high, &
        count, native_status, distribution, status)
        !! Custom-statistic native bootstrap by independent columns; columns visit in increasing order.
        !! Callbacks receive unfiltered values unless NaN omission is requested.
        !! n_draws=n_resamples; output capacity includes NaN padding after count.
        !! @dimension n_x = size(x,1)
        !! @require n_x >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        !! @dimension n_draws = size(distribution,1)
        !! @require n_draws >= 1
        real(dp), intent(in) :: x(:, :) !! shape (n_x,n_slices); first observation columns
        type(rng_state), intent(inout) :: state !! explicit RNG state; committed after successful transport
        procedure(callback_one) :: stat_func !! custom scalar statistic
        integer, intent(in) :: n_resamples !! replicates, 2 through INT_MAX/2
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        real(dp), intent(in) :: confidence_level !! confidence level strictly between 0 and 1
        integer, intent(in) :: method_code !! 0 BCa; 1 percentile; 2 basic
        integer, intent(in) :: allow_singleton !! 0 require two observations; 1 permit one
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
        if (ns == huge(0)) return
        if (int(n_resamples,int64)*int(ns,int64) > int(huge(0),int64)) return
        if (nan_policy < 0 .or. nan_policy > 2) return
        if (size(x,1) > huge(0)/2) return
        if (.not. ieee_is_finite(confidence_level)) return
        if (confidence_level <= 0.0_dp .or. confidence_level >= 1.0_dp) return
        if (method_code < 0 .or. method_code > 2) return
        if (allow_singleton < 0 .or. allow_singleton > 1) return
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
            r = bootstrap(a, stat_func, trial, n_resamples, &
                confidence_level, alternative_name(alternative_code), trim(method_name(method_code)), &
                allow_singleton=allow_singleton == 1)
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
    end subroutine callbacks_bootstrap_one

    recursive subroutine callbacks_bootstrap_two( &
        x, y, state, stat_func, n_resamples, alternative_code, &
        confidence_level, method_code, paired, nan_policy, statistic, standard_error, &
        confidence_low, confidence_high, count, native_status, distribution, status)
        !! Custom-statistic native bootstrap by independent columns; columns visit in increasing order.
        !! Callbacks receive unfiltered values unless NaN omission is requested.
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
        procedure(callback_two) :: stat_func !! custom scalar statistic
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
        if (ns == huge(0)) return
        if (int(n_resamples,int64)*int(ns,int64) > int(huge(0),int64)) return
        if (nan_policy < 0 .or. nan_policy > 2) return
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
            r = bootstrap(a, b, stat_func, trial, n_resamples, &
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
    end subroutine callbacks_bootstrap_two

    recursive subroutine callbacks_bootstrap_percentile( &
        x, state, stat_func, n_resamples, confidence_level, &
        nan_policy, statistic, standard_error, confidence_low, confidence_high, &
        count, native_status, distribution, status)
        !! Custom-statistic native bootstrap by independent columns; columns visit in increasing order.
        !! Callbacks receive unfiltered values unless NaN omission is requested.
        !! n_draws=n_resamples; output capacity includes NaN padding after count.
        !! @dimension n_x = size(x,1)
        !! @require n_x >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        !! @dimension n_draws = size(distribution,1)
        !! @require n_draws >= 1
        real(dp), intent(in) :: x(:, :) !! shape (n_x,n_slices); first observation columns
        type(rng_state), intent(inout) :: state !! explicit RNG state; committed after successful transport
        procedure(callback_one) :: stat_func !! custom scalar statistic
        integer, intent(in) :: n_resamples !! replicates, 2 through INT_MAX/2
        real(dp), intent(in) :: confidence_level !! confidence level strictly between 0 and 1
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
        ns = size(x,2)
        if (ns == huge(0)) return
        if (int(n_resamples,int64)*int(ns,int64) > int(huge(0),int64)) return
        if (nan_policy < 0 .or. nan_policy > 2) return
        if (size(x,1) > huge(0)/2) return
        if (.not. ieee_is_finite(confidence_level)) return
        if (confidence_level <= 0.0_dp .or. confidence_level >= 1.0_dp) return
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
            r = bootstrap_percentile(a,stat_func,trial,n_resamples,confidence_level)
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
    end subroutine callbacks_bootstrap_percentile

    recursive subroutine callbacks_permutation_test( &
        x, y, state, stat_func, n_resamples, alternative_code, &
        permutation_code, nan_policy, statistic, pvalue, count, native_status, &
        exact, distribution, status)
        !! Custom-statistic native permutation by independent columns; columns visit in increasing order.
        !! Callbacks receive unfiltered values unless NaN omission is requested.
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
        procedure(callback_two) :: stat_func !! custom scalar statistic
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
        if (ns == huge(0)) return
        if (int(n_resamples,int64)*int(ns,int64) > int(huge(0),int64)) return
        if (nan_policy < 0 .or. nan_policy > 2) return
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
            r = permutation_test(a,b,stat_func,trial,n_resamples,alternative_name(alternative_code), &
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
    end subroutine callbacks_permutation_test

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
end module scifort_resampling_callbacks_bridge
