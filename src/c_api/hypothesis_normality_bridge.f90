! SPDX-License-Identifier: MIT
module scifort_hypothesis_normality_bridge
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_goodness_of_fit, only : skewtest, kurtosistest, normaltest, jarque_bera, &
        shapiro, anderson, significance_result, shapiro_result, anderson_result
    implicit none
    private
    public :: slices_skewtest, slices_kurtosistest, slices_normaltest, slices_jarque_bera
    public :: slices_shapiro, slices_anderson
contains

    subroutine slices_skewtest(x,alternative_code,nan_policy,statistic,pvalue,status)
        !! Evaluate a native moment-based normality test independently by column.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit NaNs; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native p-value
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        call moment_columns(x,1,alternative_code,nan_policy,statistic,pvalue,status)
    end subroutine slices_skewtest

    subroutine slices_kurtosistest(x,alternative_code,nan_policy,statistic,pvalue,status)
        !! Evaluate a native moment-based normality test independently by column.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit NaNs; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native p-value
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        call moment_columns(x,2,alternative_code,nan_policy,statistic,pvalue,status)
    end subroutine slices_kurtosistest

    subroutine slices_normaltest(x,nan_policy,statistic,pvalue,status)
        !! Evaluate a native moment-based normality test independently by column.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit NaNs; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native p-value
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        call moment_columns(x,3,0,nan_policy,statistic,pvalue,status)
    end subroutine slices_normaltest

    subroutine slices_jarque_bera(x,nan_policy,statistic,pvalue,status)
        !! Evaluate a native moment-based normality test independently by column.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit NaNs; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native p-value
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        call moment_columns(x,4,0,nan_policy,statistic,pvalue,status)
    end subroutine slices_jarque_bera

    subroutine moment_columns(x,method,alternative_code,nan_policy,statistic,pvalue,status)
        !! nr=size(x,1)>=0; ns=size(x,2)>=0. Conservative pre-omission integer limits apply.
        real(dp), intent(in) :: x(:, :) !! shape (nr,ns); observation columns
        integer, intent(in) :: method !! 1 skew; 2 kurtosis; 3 omnibus; 4 Jarque-Bera
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit NaNs; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (ns); native statistics
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (ns); native p-values
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        type(significance_result) :: r
        real(dp), allocatable :: sample(:)
        integer :: i
        character(len=9) :: alternative

        status = 1
        if (alternative_code < 0 .or. alternative_code > 2) return
        if (nan_policy < 0 .or. nan_policy > 2) return
        if (method == 1 .and. size(x,1) > 46300) return
        if ((method == 2 .or. method == 3) .and. size(x,1) > 1290) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x))) return
        end if
        alternative = 'two-sided'
        if (alternative_code == 1) alternative = 'less'
        if (alternative_code == 2) alternative = 'greater'
        allocate(statistic(size(x,2)),pvalue(size(x,2)))
        do i=1,size(x,2)
            sample = x(:,i)
            if (nan_policy == 1) sample = pack(x(:,i),.not. ieee_is_nan(x(:,i)))
            select case (method)
            case (1)
                r = skewtest(sample,alternative)
            case (2)
                r = kurtosistest(sample,alternative)
            case (3)
                r = normaltest(sample)
            case (4)
                r = jarque_bera(sample)
            end select
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
        end do
        status = 0
    end subroutine moment_columns

    subroutine slices_shapiro(x,nan_policy,statistic,pvalue,native_status,status)
        !! Evaluate native Shapiro-Wilk tests and retain numerical/warning statuses.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit NaNs; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native W statistics
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); approximate p-values
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); native numerical status
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        type(shapiro_result) :: r
        real(dp), allocatable :: sample(:)
        integer :: i

        status = 1
        if (nan_policy < 0 .or. nan_policy > 2 .or. size(x,1) > huge(0)/2) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x))) return
        end if
        allocate(statistic(size(x,2)),pvalue(size(x,2)),native_status(size(x,2)))
        do i=1,size(x,2)
            sample = x(:,i)
            if (nan_policy == 1) sample = pack(x(:,i),.not. ieee_is_nan(x(:,i)))
            r = shapiro(sample)
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            native_status(i) = r%status
        end do
        status = 0
    end subroutine slices_shapiro

    subroutine slices_anderson(x,dist_code,interpolate_pvalue,nan_policy,statistic,pvalue, &
            native_status,critical_values,significance_level,fit_params,status)
        !! Evaluate fitted-family Anderson-Darling tests; retain all native result fields.
        !! Output-only n_levels is 6 for logistic, otherwise 5; n_fit is always 2.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @dimension n_levels = size(critical_values,1)
        !! @dimension n_fit = size(fit_params,1)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        !! @require n_levels >= 0
        !! @require n_fit >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        integer, intent(in) :: dist_code !! 0 norm; 1 expon; 2 logistic; 3 gumbel_l; 4 gumbel_r
        integer, intent(in) :: interpolate_pvalue !! 0 disabled; 1 native table interpolation
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit NaNs; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native A2 statistics
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); NaN unless interpolation requested
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); native numerical status
        real(dp), allocatable, intent(out) :: critical_values(:, :) !! shape (n_levels,n_slices); critical values
        real(dp), allocatable, intent(out) :: significance_level(:, :) !! shape (n_levels,n_slices); percentages
        real(dp), allocatable, intent(out) :: fit_params(:, :) !! shape (n_fit,n_slices); location then scale
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        type(anderson_result) :: r
        real(dp), allocatable :: sample(:)
        integer :: i, levels
        character(len=8) :: family

        status = 1
        if (dist_code < 0 .or. dist_code > 4 .or. nan_policy < 0 .or. nan_policy > 2) return
        if (interpolate_pvalue < 0 .or. interpolate_pvalue > 1) return
        if (size(x,1) > huge(0)/2) return
        if (dist_code == 0 .and. size(x,1) > 46340) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x))) return
        end if
        family = 'norm'
        if (dist_code == 1) family = 'expon'
        if (dist_code == 2) family = 'logistic'
        if (dist_code == 3) family = 'gumbel_l'
        if (dist_code == 4) family = 'gumbel_r'
        levels = 5
        if (dist_code == 2) levels = 6
        allocate(statistic(size(x,2)),pvalue(size(x,2)),native_status(size(x,2)))
        allocate(critical_values(levels,size(x,2)),significance_level(levels,size(x,2)))
        allocate(fit_params(2,size(x,2)))
        critical_values = quiet_nan(0.0_dp)
        significance_level = quiet_nan(0.0_dp)
        fit_params = quiet_nan(0.0_dp)
        do i=1,size(x,2)
            sample = x(:,i)
            if (nan_policy == 1) sample = pack(x(:,i),.not. ieee_is_nan(x(:,i)))
            r = anderson(sample,trim(family),interpolate_pvalue == 1)
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            native_status(i) = r%status
            if (r%status /= 0) cycle
            if (.not. allocated(r%critical_values) .or. .not. allocated(r%significance_level)) then
                status = 3
                return
            end if
            if (.not. allocated(r%fit_params)) then
                status = 3
                return
            end if
            if (size(r%critical_values) /= levels .or. size(r%significance_level) /= levels .or. &
                    size(r%fit_params) /= 2) then
                status = 3
                return
            end if
            critical_values(:,i) = r%critical_values
            significance_level(:,i) = r%significance_level
            fit_params(:,i) = r%fit_params
        end do
        status = 0
    end subroutine slices_anderson
end module scifort_hypothesis_normality_bridge
