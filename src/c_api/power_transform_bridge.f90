! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_power_transform_bridge
    !! Caller-owned transform fits, optimizers and likelihood reductions.
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_power_transform_engine, only : native_boxcox_fit => boxcox_fit, &
        native_yeojohnson_fit => yeojohnson_fit, native_boxcox_normmax => boxcox_normmax, &
        native_yeojohnson_normmax => yeojohnson_normmax, &
        native_boxcox_normmax_all => boxcox_normmax_all, &
        native_boxcox_llf => boxcox_llf_vector, native_yeojohnson_llf => yeojohnson_llf_vector
    implicit none
    private
    public :: power_boxcox_fit
    public :: power_boxcox_llf
    public :: power_boxcox_llf_columns
    public :: power_boxcox_llf_grid
    public :: power_yeojohnson_fit
    public :: power_yeojohnson_llf
    public :: power_yeojohnson_llf_columns
    public :: power_yeojohnson_llf_grid
    public :: power_boxcox_normmax
    public :: power_yeojohnson_normmax
    public :: power_boxcox_normmax_all
contains

    subroutine power_boxcox_fit(x, y, lmbda, status)
        !! Fit and apply the native boxcox transform with caller-owned output.
        !! @dimension n = size(x)
        !! @require n >= 0
        !! @when n == 0: y is empty and lmbda is NaN
        !! Output y has shape (n); the safe finite-sample subset is documented in the API guide.
        real(dp), intent(in) :: x(:) !! shape (n); input observations
        real(dp), intent(out) :: y(:) !! shape (n); fitted transformed observations
        real(dp), intent(out) :: lmbda !! fitted transform power; NaN for empty input
        integer, intent(out) :: status !! 0 success; 1 mismatched output; 2 invalid data
        real(dp), allocatable :: work(:)

        status = 1
        if (size(y) /= size(x)) return
        status = 2
        if (.not. valid_fit_sample(x, .false., .true.)) return
        call native_boxcox_fit(x, work, lmbda)
        y = work
        status = 0
    end subroutine power_boxcox_fit

    subroutine power_boxcox_llf(x, lmbda, nan_policy, value, status)
        !! Evaluate native boxcox likelihoods without exposing terminating NaN-policy paths.
        !! @dimension n = size(x)
        !! @require n >= 0
        !! @when n == 0: the likelihood is NaN
        real(dp), intent(in) :: x(:) !! shape (n); observations in one reduction slice
        real(dp), intent(in) :: lmbda !! transform power
        integer, intent(in) :: nan_policy !! 0 propagate, 1 omit, 2 reject NaNs
        real(dp), intent(out) :: value !! native likelihood result, including NaN/infinity
        integer, intent(out) :: status !! 0 success; 1 mismatched output; 2 invalid NaN policy/data
        character(len=12) :: policy

        status = 2
        policy = nan_policy_name(nan_policy)
        if (len_trim(policy) == 0) return
        if (nan_policy == 2 .and. any(ieee_is_nan(x))) return
        value = native_boxcox_llf(lmbda, x, nan_policy=policy)
        status = 0
    end subroutine power_boxcox_llf

    subroutine power_boxcox_llf_columns(data, lmbda, nan_policy, values, status)
        !! Evaluate native boxcox likelihoods without exposing terminating NaN-policy paths.
        !! @dimension n = size(data,1)
        !! @require n >= 0
        !! @dimension k = size(data,2)
        !! @require k >= 0
        !! @when n == 0: each of the k column likelihoods is NaN
        !! @when k == 0: values is empty
        real(dp), intent(in) :: data(:,:) !! shape (n,k); one sample per column
        real(dp), intent(in) :: lmbda !! shared transform power
        integer, intent(in) :: nan_policy !! 0 propagate, 1 omit, 2 reject NaNs
        real(dp), intent(out) :: values(:) !! shape (k); likelihood of each column
        integer, intent(out) :: status !! 0 success; 1 mismatched output; 2 invalid NaN policy/data
        character(len=12) :: policy
        integer :: j

        status = 1
        if (size(values) /= size(data,2)) return
        status = 2
        policy = nan_policy_name(nan_policy)
        if (len_trim(policy) == 0) return
        if (nan_policy == 2 .and. any(ieee_is_nan(data))) return
        do j = 1, size(values)
            values(j) = native_boxcox_llf(lmbda, data(:,j), nan_policy=policy)
        end do
        status = 0
    end subroutine power_boxcox_llf_columns

    subroutine power_boxcox_llf_grid(x, powers, nan_policy, values, status)
        !! Evaluate native boxcox likelihoods without exposing terminating NaN-policy paths.
        !! @dimension n = size(x)
        !! @require n >= 0
        !! @dimension k = size(powers)
        !! @require k >= 0
        !! @when n == 0: each requested likelihood is NaN
        !! @when k == 0: values is empty; policy validation still applies
        real(dp), intent(in) :: x(:) !! shape (n); shared observations
        real(dp), intent(in) :: powers(:) !! shape (k); candidate transform powers
        integer, intent(in) :: nan_policy !! 0 propagate, 1 omit, 2 reject NaNs
        real(dp), intent(out) :: values(:) !! shape (k); likelihood at each candidate power
        integer, intent(out) :: status !! 0 success; 1 mismatched output; 2 invalid NaN policy/data
        character(len=12) :: policy
        integer :: j

        status = 1
        if (size(values) /= size(powers)) return
        status = 2
        policy = nan_policy_name(nan_policy)
        if (len_trim(policy) == 0) return
        if (nan_policy == 2 .and. any(ieee_is_nan(x))) return
        do j = 1, size(powers)
            values(j) = native_boxcox_llf(powers(j), x, nan_policy=policy)
        end do
        status = 0
    end subroutine power_boxcox_llf_grid

    subroutine power_yeojohnson_fit(x, y, lmbda, status)
        !! Fit and apply the native yeojohnson transform with caller-owned output.
        !! @dimension n = size(x)
        !! @require n >= 0
        !! @when n == 0: y is empty and lmbda is NaN
        !! Output y has shape (n); the safe finite-sample subset is documented in the API guide.
        real(dp), intent(in) :: x(:) !! shape (n); input observations
        real(dp), intent(out) :: y(:) !! shape (n); fitted transformed observations
        real(dp), intent(out) :: lmbda !! fitted transform power; NaN for empty input
        integer, intent(out) :: status !! 0 success; 1 mismatched output; 2 invalid data
        real(dp), allocatable :: work(:)

        status = 1
        if (size(y) /= size(x)) return
        status = 2
        if (.not. valid_fit_sample(x, .true., .true.)) return
        call native_yeojohnson_fit(x, work, lmbda)
        y = work
        status = 0
    end subroutine power_yeojohnson_fit

    subroutine power_yeojohnson_llf(x, lmbda, nan_policy, value, status)
        !! Evaluate native yeojohnson likelihoods without exposing terminating NaN-policy paths.
        !! @dimension n = size(x)
        !! @require n >= 0
        !! @when n == 0: the likelihood is NaN
        real(dp), intent(in) :: x(:) !! shape (n); observations in one reduction slice
        real(dp), intent(in) :: lmbda !! transform power
        integer, intent(in) :: nan_policy !! 0 propagate, 1 omit, 2 reject NaNs
        real(dp), intent(out) :: value !! native likelihood result, including NaN/infinity
        integer, intent(out) :: status !! 0 success; 1 mismatched output; 2 invalid NaN policy/data
        character(len=12) :: policy

        status = 2
        policy = nan_policy_name(nan_policy)
        if (len_trim(policy) == 0) return
        if (nan_policy == 2 .and. any(ieee_is_nan(x))) return
        value = native_yeojohnson_llf(lmbda, x, nan_policy=policy)
        status = 0
    end subroutine power_yeojohnson_llf

    subroutine power_yeojohnson_llf_columns(data, lmbda, nan_policy, values, status)
        !! Evaluate native yeojohnson likelihoods without exposing terminating NaN-policy paths.
        !! @dimension n = size(data,1)
        !! @require n >= 0
        !! @dimension k = size(data,2)
        !! @require k >= 0
        !! @when n == 0: each of the k column likelihoods is NaN
        !! @when k == 0: values is empty
        real(dp), intent(in) :: data(:,:) !! shape (n,k); one sample per column
        real(dp), intent(in) :: lmbda !! shared transform power
        integer, intent(in) :: nan_policy !! 0 propagate, 1 omit, 2 reject NaNs
        real(dp), intent(out) :: values(:) !! shape (k); likelihood of each column
        integer, intent(out) :: status !! 0 success; 1 mismatched output; 2 invalid NaN policy/data
        character(len=12) :: policy
        integer :: j

        status = 1
        if (size(values) /= size(data,2)) return
        status = 2
        policy = nan_policy_name(nan_policy)
        if (len_trim(policy) == 0) return
        if (nan_policy == 2 .and. any(ieee_is_nan(data))) return
        do j = 1, size(values)
            values(j) = native_yeojohnson_llf(lmbda, data(:,j), nan_policy=policy)
        end do
        status = 0
    end subroutine power_yeojohnson_llf_columns

    subroutine power_yeojohnson_llf_grid(x, powers, nan_policy, values, status)
        !! Evaluate native yeojohnson likelihoods without exposing terminating NaN-policy paths.
        !! @dimension n = size(x)
        !! @require n >= 0
        !! @dimension k = size(powers)
        !! @require k >= 0
        !! @when n == 0: each requested likelihood is NaN
        !! @when k == 0: values is empty; policy validation still applies
        real(dp), intent(in) :: x(:) !! shape (n); shared observations
        real(dp), intent(in) :: powers(:) !! shape (k); candidate transform powers
        integer, intent(in) :: nan_policy !! 0 propagate, 1 omit, 2 reject NaNs
        real(dp), intent(out) :: values(:) !! shape (k); likelihood at each candidate power
        integer, intent(out) :: status !! 0 success; 1 mismatched output; 2 invalid NaN policy/data
        character(len=12) :: policy
        integer :: j

        status = 1
        if (size(values) /= size(powers)) return
        status = 2
        policy = nan_policy_name(nan_policy)
        if (len_trim(policy) == 0) return
        if (nan_policy == 2 .and. any(ieee_is_nan(x))) return
        do j = 1, size(powers)
            values(j) = native_yeojohnson_llf(powers(j), x, nan_policy=policy)
        end do
        status = 0
    end subroutine power_yeojohnson_llf_grid

    subroutine power_boxcox_normmax(x, bracket, method, lmbda, status)
        !! Optimize native transform objectives after validating the safe sample/search subset.
        !! @dimension n = size(x)
        !! @require n >= 0
        !! @dimension b = size(bracket)
        !! @require b >= 0
        !! Require a finite nonconstant sample with n>=2, except Yeo-Johnson all-zero samples.
        !! Bracket length b=0 uses [-2,2]; b=2 is a finite increasing expansion seed.
        real(dp), intent(in) :: x(:) !! shape (n); finite sample; positive for Box-Cox
        real(dp), intent(in) :: bracket(:) !! shape (b); empty default or two-entry search seed
        integer, intent(in) :: method !! 0 Pearson correlation, 1 maximum likelihood
        real(dp), intent(out) :: lmbda !! optimized transform power
        integer, intent(out) :: status !! 0 success; 2 invalid sample, bracket or method
        character(len=8) :: objective

        status = 2
        if (.not. valid_fit_sample(x, .false., .false.)) return
        if (.not. valid_bracket(bracket)) return
        select case (method)
        case (0)
            objective = 'pearsonr'
        case (1)
            objective = 'mle'
        case default
            return
        end select
        if (size(bracket) == 0) then
            lmbda = native_boxcox_normmax(x, method=objective)
        else
            lmbda = native_boxcox_normmax(x, method=objective, brack=bracket)
        end if
        status = 0
    end subroutine power_boxcox_normmax

    subroutine power_yeojohnson_normmax(x, bracket, lmbda, status)
        !! Optimize native transform objectives after validating the safe sample/search subset.
        !! @dimension n = size(x)
        !! @require n >= 0
        !! @dimension b = size(bracket)
        !! @require b >= 0
        !! Require a finite nonconstant sample with n>=2, except Yeo-Johnson all-zero samples.
        !! Bracket length b=0 uses [-2,2]; b=2 is a finite increasing expansion seed.
        real(dp), intent(in) :: x(:) !! shape (n); finite sample; positive for Box-Cox
        real(dp), intent(in) :: bracket(:) !! shape (b); empty default or two-entry search seed
        real(dp), intent(out) :: lmbda !! optimized transform power
        integer, intent(out) :: status !! 0 success; 2 invalid sample, bracket or method

        status = 2
        if (.not. valid_fit_sample(x, .true., .false.)) return
        if (.not. valid_bracket(bracket)) return
        if (size(bracket) == 0) then
            lmbda = native_yeojohnson_normmax(x)
        else
            lmbda = native_yeojohnson_normmax(x, brack=bracket)
        end if
        status = 0
    end subroutine power_yeojohnson_normmax

    subroutine power_boxcox_normmax_all(x, bracket, pearson, mle, status)
        !! Optimize native transform objectives after validating the safe sample/search subset.
        !! @dimension n = size(x)
        !! @require n >= 0
        !! @dimension b = size(bracket)
        !! @require b >= 0
        !! Require a finite nonconstant sample with n>=2, except Yeo-Johnson all-zero samples.
        !! Bracket length b=0 uses [-2,2]; b=2 is a finite increasing expansion seed.
        real(dp), intent(in) :: x(:) !! shape (n); finite sample; positive for Box-Cox
        real(dp), intent(in) :: bracket(:) !! shape (b); empty default or two-entry search seed
        real(dp), intent(out) :: pearson !! Pearson-correlation maximizing power
        real(dp), intent(out) :: mle !! maximum-likelihood power
        integer, intent(out) :: status !! 0 success; 2 invalid sample, bracket or method
        real(dp) :: pair(2)

        status = 2
        if (.not. valid_fit_sample(x, .false., .false.)) return
        if (.not. valid_bracket(bracket)) return
        if (size(bracket) == 0) then
            pair = native_boxcox_normmax_all(x)
        else
            pair = native_boxcox_normmax_all(x, brack=bracket)
        end if
        pearson = pair(1)
        mle = pair(2)
        status = 0
    end subroutine power_boxcox_normmax_all

    pure function valid_fit_sample(x, is_yj, allow_empty) result(valid)
        !! Validate a finite sample before a native fit/search; n=size(x)>=0.
        !! Nonempty samples need n>=2 and variation, except Yeo-Johnson zeros.
        real(dp), intent(in) :: x(:) !! shape (n); sample, positive for Box-Cox
        logical, intent(in) :: is_yj !! permit signed observations and the all-zero convention
        logical, intent(in) :: allow_empty !! allow the empty fitted-transform result
        logical :: valid

        valid = allow_empty
        if (size(x) == 0) return
        valid = .false.
        if (.not. all(ieee_is_finite(x))) return
        if (.not. is_yj) then
            if (any(x <= 0.0_dp)) return
        else if (all(x == 0.0_dp)) then
            valid = .true.
            return
        end if
        if (size(x) < 2) return
        if (maxval(x) == minval(x)) return
        valid = .true.
    end function valid_fit_sample

    pure function valid_bracket(bracket) result(valid)
        !! Accept empty native defaults or a finite increasing pair; b=size(bracket)>=0.
        real(dp), intent(in) :: bracket(:) !! shape (b); search seed of length zero or two
        logical :: valid

        valid = .true.
        if (size(bracket) == 0) return
        valid = .false.
        if (size(bracket) /= 2) return
        if (.not. all(ieee_is_finite(bracket))) return
        valid = bracket(1) < bracket(2)
    end function valid_bracket

    pure function nan_policy_name(id) result(policy)
        !! Map the stable NaN-policy ID; unsupported IDs produce an empty name.
        integer, intent(in) :: id !! 0 propagate, 1 omit, 2 reject NaNs
        character(len=12) :: policy

        select case (id)
        case (0)
            policy = 'propagate'
        case (1)
            policy = 'omit'
        case (2)
            policy = 'raise'
        case default
            policy = ''
        end select
    end function nan_policy_name
end module scifort_power_transform_bridge
