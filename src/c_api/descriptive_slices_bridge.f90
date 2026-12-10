! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors

module scifort_descriptive_slices_bridge
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_descriptive_lowrank, only : sem, variation, iqr, &
        median_abs_deviation, moment, skew, kurtosis, gmean, hmean, pmean
    use scifort_descriptive_named_scale_engine, only : named_iqr_scale, named_mad_scale
    use scifort_descriptive_standardize_engine, only : zscore_all_assumed_rank, &
        gzscore_all_assumed_rank, zmap_all_assumed_rank, gstd_vector_core
    use scifort_descriptive_trimmed_engine, only : trimmed_stat_vector, &
        trimmed_kind_mean, trimmed_kind_var, trimmed_kind_std, trimmed_kind_sem, &
        trimmed_kind_min, trimmed_kind_max
    use scifort_descriptive_proportion_trim_engine, only : trim_mean_vector
    implicit none
    private

    public :: slices_sem
    public :: slices_variation
    public :: slices_iqr
    public :: slices_median_abs_deviation
    public :: slices_moment
    public :: slices_skew
    public :: slices_kurtosis

    public :: slices_gmean, slices_hmean, slices_pmean

    public :: slices_zscore, slices_gzscore, slices_zmap, slices_gstd

    public :: slices_trim_mean, slices_tmean, slices_tvar, slices_tstd, slices_tsem
    public :: slices_tmin, slices_tmax

contains

    pure subroutine slices_sem( &
        x, ddof, nan_policy, value, status)
        !! Evaluate native sem independently for each column.
        !! n_obs=size(x,1), n_slices=size(x,2); zero extents are permitted.
        !! NaNs are omitted per slice or rejected before allocation; native raise is never called.
        !! Invalid calls leave value unallocated; valid numerical NaNs retain status zero.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observations by column
        integer, intent(in) :: ddof !! divisor adjustment; nonnegative; default 1
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit NaNs; 2 reject NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); statistic per column
        integer, intent(out) :: status !! 0 valid; 1 invalid option; 2 NaN rejected
        character(len=9) :: policy
        integer :: i

        status = 1
        if (ddof < 0) return
        call prepare_slices(x,nan_policy,policy,status)
        if (status /= 0) return
        allocate(value(size(x,2)))
        do i=1,size(x,2)
            value(i) = sem(x(:,i), &
                ddof=ddof,nan_policy=policy)
        end do
    end subroutine slices_sem

    pure subroutine slices_variation( &
        x, ddof, nan_policy, value, status)
        !! Evaluate native variation independently for each column.
        !! n_obs=size(x,1), n_slices=size(x,2); zero extents are permitted.
        !! NaNs are omitted per slice or rejected before allocation; native raise is never called.
        !! Invalid calls leave value unallocated; valid numerical NaNs retain status zero.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observations by column
        integer, intent(in) :: ddof !! divisor adjustment; nonnegative; default 0
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit NaNs; 2 reject NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); statistic per column
        integer, intent(out) :: status !! 0 valid; 1 invalid option; 2 NaN rejected
        character(len=9) :: policy
        integer :: i

        status = 1
        if (ddof < 0) return
        call prepare_slices(x,nan_policy,policy,status)
        if (status /= 0) return
        allocate(value(size(x,2)))
        do i=1,size(x,2)
            value(i) = variation(x(:,i), &
                ddof=ddof,nan_policy=policy)
        end do
    end subroutine slices_variation

    pure subroutine slices_iqr( &
        x, lower, upper, scale, normal_scale, nan_policy, value, status)
        !! Evaluate native iqr independently for each column.
        !! n_obs=size(x,1), n_slices=size(x,2); zero extents are permitted.
        !! NaNs are omitted per slice or rejected before allocation; native raise is never called.
        !! Invalid calls leave value unallocated; valid numerical NaNs retain status zero.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observations by column
        real(dp), intent(in) :: lower !! lower percentile endpoint in [0,100]
        real(dp), intent(in) :: upper !! upper percentile endpoint in [0,100]
        real(dp), intent(in) :: scale !! numeric divisor; ignored when normal_scale=1
        integer, intent(in) :: normal_scale !! 0 numeric scale; 1 normal-reference scale
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit NaNs; 2 reject NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); statistic per column
        integer, intent(out) :: status !! 0 valid; 1 invalid option; 2 NaN rejected
        character(len=9) :: policy
        integer :: i
        real(dp) :: divisor

        status = 1
        if (normal_scale /= 0 .and. normal_scale /= 1) return
        if (ieee_is_nan(lower) .or. ieee_is_nan(upper)) return
        if (min(lower,upper) < 0.0_dp .or. max(lower,upper) > 100.0_dp) return
        call prepare_slices(x,nan_policy,policy,status)
        if (status /= 0) return
        divisor = scale
        if (normal_scale == 1) divisor = named_iqr_scale('normal')
        allocate(value(size(x,2)))
        do i=1,size(x,2)
            value(i) = iqr(x(:,i), &
                rng=[lower,upper],scale=divisor,nan_policy=policy)
        end do
    end subroutine slices_iqr

    pure subroutine slices_median_abs_deviation( &
        x, scale, normal_scale, nan_policy, value, status)
        !! Evaluate native median_abs_deviation independently for each column.
        !! n_obs=size(x,1), n_slices=size(x,2); zero extents are permitted.
        !! NaNs are omitted per slice or rejected before allocation; native raise is never called.
        !! Invalid calls leave value unallocated; valid numerical NaNs retain status zero.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observations by column
        real(dp), intent(in) :: scale !! numeric divisor; ignored when normal_scale=1
        integer, intent(in) :: normal_scale !! 0 numeric scale; 1 normal-reference scale
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit NaNs; 2 reject NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); statistic per column
        integer, intent(out) :: status !! 0 valid; 1 invalid option; 2 NaN rejected
        character(len=9) :: policy
        integer :: i
        real(dp) :: divisor

        status = 1
        if (normal_scale /= 0 .and. normal_scale /= 1) return
        call prepare_slices(x,nan_policy,policy,status)
        if (status /= 0) return
        divisor = scale
        if (normal_scale == 1) divisor = named_mad_scale('normal')
        allocate(value(size(x,2)))
        do i=1,size(x,2)
            value(i) = median_abs_deviation(x(:,i), &
                scale=divisor,nan_policy=policy)
        end do
    end subroutine slices_median_abs_deviation

    pure subroutine slices_moment( &
        x, order, has_center, center, nan_policy, value, status)
        !! Evaluate native moment independently for each column.
        !! n_obs=size(x,1), n_slices=size(x,2); zero extents are permitted.
        !! NaNs are omitted per slice or rejected before allocation; native raise is never called.
        !! Invalid calls leave value unallocated; valid numerical NaNs retain status zero.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observations by column
        integer, intent(in) :: order !! nonnegative scalar moment order; default 1
        integer, intent(in) :: has_center !! 0 uses sample mean; 1 uses center
        real(dp), intent(in) :: center !! fixed center; ignored when has_center=0
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit NaNs; 2 reject NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); statistic per column
        integer, intent(out) :: status !! 0 valid; 1 invalid option; 2 NaN rejected
        character(len=9) :: policy
        integer :: i

        status = 1
        if (order < 0) return
        if (has_center /= 0 .and. has_center /= 1) return
        call prepare_slices(x,nan_policy,policy,status)
        if (status /= 0) return
        allocate(value(size(x,2)))
        do i=1,size(x,2)
            if (has_center == 1) then
                value(i) = moment(x(:,i),order=order,center=center,nan_policy=policy)
            else
                value(i) = moment(x(:,i),order=order,nan_policy=policy)
            end if
        end do
    end subroutine slices_moment

    pure subroutine slices_skew( &
        x, bias, nan_policy, value, status)
        !! Evaluate native skew independently for each column.
        !! n_obs=size(x,1), n_slices=size(x,2); zero extents are permitted.
        !! NaNs are omitted per slice or rejected before allocation; native raise is never called.
        !! Invalid calls leave value unallocated; valid numerical NaNs retain status zero.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observations by column
        integer, intent(in) :: bias !! 0 bias corrected; 1 biased estimator
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit NaNs; 2 reject NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); statistic per column
        integer, intent(out) :: status !! 0 valid; 1 invalid option; 2 NaN rejected
        character(len=9) :: policy
        integer :: i

        status = 1
        if (bias /= 0 .and. bias /= 1) return
        call prepare_slices(x,nan_policy,policy,status)
        if (status /= 0) return
        allocate(value(size(x,2)))
        do i=1,size(x,2)
            value(i) = skew(x(:,i), &
                bias=(bias==1),nan_policy=policy)
        end do
    end subroutine slices_skew

    pure subroutine slices_kurtosis( &
        x, fisher, bias, nan_policy, value, status)
        !! Evaluate native kurtosis independently for each column.
        !! n_obs=size(x,1), n_slices=size(x,2); zero extents are permitted.
        !! NaNs are omitted per slice or rejected before allocation; native raise is never called.
        !! Invalid calls leave value unallocated; valid numerical NaNs retain status zero.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observations by column
        integer, intent(in) :: fisher !! 0 Pearson kurtosis; 1 Fisher excess
        integer, intent(in) :: bias !! 0 bias corrected; 1 biased estimator
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit NaNs; 2 reject NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); statistic per column
        integer, intent(out) :: status !! 0 valid; 1 invalid option; 2 NaN rejected
        character(len=9) :: policy
        integer :: i

        status = 1
        if (fisher /= 0 .and. fisher /= 1) return
        if (bias /= 0 .and. bias /= 1) return
        call prepare_slices(x,nan_policy,policy,status)
        if (status /= 0) return
        allocate(value(size(x,2)))
        do i=1,size(x,2)
            value(i) = kurtosis(x(:,i), &
                fisher=(fisher==1),bias=(bias==1),nan_policy=policy)
        end do
    end subroutine slices_kurtosis

    pure subroutine slices_gmean( &
        x, weights, has_weights, nan_policy, value, status)
        !! Evaluate native gmean for each observation column.
        !! n_obs=size(x,1), n_slices=size(x,2); zero extents are permitted.
        !! Active weights match x exactly; ignored weights still require matching shape.
        !! NaN rejection checks both active inputs before allocation; native raise is never called.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); nonnegative observations
        real(dp), intent(in) :: weights(:, :) !! shape (n_obs,n_slices); weights by column
        integer, intent(in) :: has_weights !! 0 omit weights; 1 apply weights
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit NaN pairs; 2 reject NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); mean per column
        integer, intent(out) :: status !! 0 valid; 1 invalid option/shape; 2 NaN rejected
        character(len=9) :: policy
        integer :: i

        status = 1
        if (any(shape(weights) /= shape(x))) return
        if (has_weights /= 0 .and. has_weights /= 1) return
        call prepare_slices(x,nan_policy,policy,status)
        if (status /= 0) return
        if (has_weights == 1 .and. nan_policy == 2) then
            if (any(ieee_is_nan(weights))) then
                status = 2
                return
            end if
        end if
        allocate(value(size(x,2)))
        do i=1,size(x,2)
            if (has_weights == 1) then
                value(i) = gmean(x(:,i),weights=weights(:,i),nan_policy=policy)
            else
                value(i) = gmean(x(:,i),nan_policy=policy)
            end if
        end do
    end subroutine slices_gmean

    pure subroutine slices_hmean( &
        x, weights, has_weights, nan_policy, value, status)
        !! Evaluate native hmean for each observation column.
        !! n_obs=size(x,1), n_slices=size(x,2); zero extents are permitted.
        !! Active weights match x exactly; ignored weights still require matching shape.
        !! NaN rejection checks both active inputs before allocation; native raise is never called.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); nonnegative observations
        real(dp), intent(in) :: weights(:, :) !! shape (n_obs,n_slices); weights by column
        integer, intent(in) :: has_weights !! 0 omit weights; 1 apply weights
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit NaN pairs; 2 reject NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); mean per column
        integer, intent(out) :: status !! 0 valid; 1 invalid option/shape; 2 NaN rejected
        character(len=9) :: policy
        integer :: i

        status = 1
        if (any(shape(weights) /= shape(x))) return
        if (has_weights /= 0 .and. has_weights /= 1) return
        call prepare_slices(x,nan_policy,policy,status)
        if (status /= 0) return
        if (has_weights == 1 .and. nan_policy == 2) then
            if (any(ieee_is_nan(weights))) then
                status = 2
                return
            end if
        end if
        allocate(value(size(x,2)))
        do i=1,size(x,2)
            if (has_weights == 1) then
                value(i) = hmean(x(:,i),weights=weights(:,i),nan_policy=policy)
            else
                value(i) = hmean(x(:,i),nan_policy=policy)
            end if
        end do
    end subroutine slices_hmean

    pure subroutine slices_pmean( &
        x, weights, has_weights, p, nan_policy, value, status)
        !! Evaluate native pmean for each observation column.
        !! n_obs=size(x,1), n_slices=size(x,2); zero extents are permitted.
        !! Active weights match x exactly; ignored weights still require matching shape.
        !! NaN rejection checks both active inputs before allocation; native raise is never called.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); nonnegative observations
        real(dp), intent(in) :: weights(:, :) !! shape (n_obs,n_slices); weights by column
        integer, intent(in) :: has_weights !! 0 omit weights; 1 apply weights
        real(dp), intent(in) :: p !! finite power; zero selects geometric mean
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit NaN pairs; 2 reject NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); mean per column
        integer, intent(out) :: status !! 0 valid; 1 invalid option/shape; 2 NaN rejected
        character(len=9) :: policy
        integer :: i

        status = 1
        if (any(shape(weights) /= shape(x))) return
        if (has_weights /= 0 .and. has_weights /= 1) return
        call prepare_slices(x,nan_policy,policy,status)
        if (status /= 0) return
        if (has_weights == 1 .and. nan_policy == 2) then
            if (any(ieee_is_nan(weights))) then
                status = 2
                return
            end if
        end if
        allocate(value(size(x,2)))
        do i=1,size(x,2)
            if (has_weights == 1) then
                value(i) = pmean(x(:,i),p,weights=weights(:,i),nan_policy=policy)
            else
                value(i) = pmean(x(:,i),p,nan_policy=policy)
            end if
        end do
    end subroutine slices_pmean

    pure subroutine slices_zscore(x, ddof, nan_policy, value, status)
        !! Evaluate native zscore independently for each column.
        !! n_obs=size(x,1), n_slices=size(x,2); zero extents are permitted.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observations by column
        integer, intent(in) :: ddof !! nonnegative divisor adjustment
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject input NaNs
        real(dp), allocatable, intent(out) :: value(:, :) !! shape (n_obs,n_slices); native results
        integer, intent(out) :: status !! 0 valid; 1 invalid option/shape; 2 NaN; 3 result mismatch
        character(len=9) :: policy
        integer :: i
        integer, allocatable :: dims(:)
        real(dp), allocatable :: column(:)
        logical :: ok

        status = 1
        if (ddof < 0) return
        call prepare_slices(x,nan_policy,policy,status)
        if (status /= 0) return
        allocate(value(size(x,1),size(x,2)))
        do i=1,size(x,2)
            call zscore_all_assumed_rank(x(:,i),ddof,policy,column,dims,ok)
            if (.not. ok) then
                status = 3
                return
            end if
            if (size(column) /= size(x,1)) then
                status = 3
                return
            end if
            value(:,i) = column
        end do
    end subroutine slices_zscore

    pure subroutine slices_gzscore(x, ddof, nan_policy, value, status)
        !! Evaluate native gzscore independently for each column.
        !! n_obs=size(x,1), n_slices=size(x,2); zero extents are permitted.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observations by column
        integer, intent(in) :: ddof !! nonnegative divisor adjustment
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject input NaNs
        real(dp), allocatable, intent(out) :: value(:, :) !! shape (n_obs,n_slices); native results
        integer, intent(out) :: status !! 0 valid; 1 invalid option/shape; 2 NaN; 3 result mismatch
        character(len=9) :: policy
        integer :: i
        integer, allocatable :: dims(:)
        real(dp), allocatable :: column(:)
        logical :: ok

        status = 1
        if (ddof < 0) return
        call prepare_slices(x,nan_policy,policy,status)
        if (status /= 0) return
        allocate(value(size(x,1),size(x,2)))
        do i=1,size(x,2)
            call gzscore_all_assumed_rank(x(:,i),ddof,policy,column,dims,ok)
            if (.not. ok) then
                status = 3
                return
            end if
            if (size(column) /= size(x,1)) then
                status = 3
                return
            end if
            value(:,i) = column
        end do
    end subroutine slices_gzscore

    pure subroutine slices_zmap(x, compare, ddof, nan_policy, value, status)
        !! Evaluate native zmap independently for each column.
        !! n_obs=size(x,1), n_slices=size(x,2); zero extents are permitted.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        !! n_compare=size(compare,1) may differ from n_obs, including zero.
        !! @dimension n_compare = size(compare,1)
        !! @require n_compare >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observations by column
        real(dp), intent(in) :: compare(:, :) !! shape (n_compare,n_slices); reference columns
        integer, intent(in) :: ddof !! nonnegative divisor adjustment
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject input NaNs
        real(dp), allocatable, intent(out) :: value(:, :) !! shape (n_obs,n_slices); native results
        integer, intent(out) :: status !! 0 valid; 1 invalid option/shape; 2 NaN; 3 result mismatch
        character(len=9) :: policy
        integer :: i
        integer, allocatable :: dims(:)
        real(dp), allocatable :: column(:)
        logical :: ok

        status = 1
        if (ddof < 0) return
        if (size(compare,2) /= size(x,2)) return
        call prepare_slices(x,nan_policy,policy,status)
        if (status /= 0) return
        call prepare_slices(compare,nan_policy,policy,status)
        if (status /= 0) return
        allocate(value(size(x,1),size(x,2)))
        do i=1,size(x,2)
            call zmap_all_assumed_rank(x(:,i),compare(:,i),ddof,policy,column,dims,ok)
            if (.not. ok) then
                status = 3
                return
            end if
            if (size(column) /= size(x,1)) then
                status = 3
                return
            end if
            value(:,i) = column
        end do
    end subroutine slices_zmap

    pure subroutine slices_gstd(x, ddof, nan_policy, value, status)
        !! Evaluate native gstd independently for each column.
        !! n_obs=size(x,1), n_slices=size(x,2); zero extents are permitted.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observations by column
        integer, intent(in) :: ddof !! nonnegative divisor adjustment
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject input NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); native results
        integer, intent(out) :: status !! 0 valid; 1 invalid option/shape; 2 NaN; 3 result mismatch
        character(len=9) :: policy
        integer :: i

        status = 1
        if (ddof < 0) return
        call prepare_slices(x,nan_policy,policy,status)
        if (status /= 0) return
        allocate(value(size(x,2)))
        do i=1,size(x,2)
            value(i) = gstd_vector_core(x(:,i),ddof,policy)
        end do
    end subroutine slices_gstd

    pure subroutine slices_trim_mean( &
        x, proportiontocut, nan_policy, value, status)
        !! Evaluate native trim_mean independently by column.
        !! n_obs=size(x,1), n_slices=size(x,2); both extents may be zero.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        real(dp), intent(in) :: proportiontocut !! fraction per tail in [0,0.5]
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject input NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); native statistic per column
        integer, intent(out) :: status !! 0 valid; 1 invalid option; 2 NaN rejected
        integer :: i
        character(len=9) :: policy

        status = 1
        if (.not. ieee_is_finite(proportiontocut)) return
        if (proportiontocut < 0.0_dp .or. proportiontocut > 0.5_dp) return
        call prepare_slices(x,nan_policy,policy,status)
        if (status /= 0) return
        allocate(value(size(x,2)))
        do i=1,size(x,2)
            value(i) = trim_mean_vector(x(:,i),proportiontocut,policy)
        end do
    end subroutine slices_trim_mean

    pure subroutine slices_tmean( &
        x, has_lower, lower_limit, has_upper, upper_limit, include_lower, include_upper, nan_policy, value, status)
        !! Evaluate native tmean independently by column.
        !! n_obs=size(x,1), n_slices=size(x,2); both extents may be zero.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        integer, intent(in) :: has_lower !! 0 omit lower limit; 1 apply lower_limit
        real(dp), intent(in) :: lower_limit !! lower value bound; ignored when has_lower=0
        integer, intent(in) :: has_upper !! 0 omit upper limit; 1 apply upper_limit
        real(dp), intent(in) :: upper_limit !! upper value bound; ignored when has_upper=0
        integer, intent(in) :: include_lower !! 0 exclude lower endpoint; 1 include
        integer, intent(in) :: include_upper !! 0 exclude upper endpoint; 1 include
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject input NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); native statistic per column
        integer, intent(out) :: status !! 0 valid; 1 invalid option; 2 NaN rejected

        call bounded_slices(x,trimmed_kind_mean, &
            has_lower,lower_limit,has_upper,upper_limit,include_lower,include_upper,0,nan_policy,value,status)
    end subroutine slices_tmean

    pure subroutine slices_tvar( &
        x, has_lower, lower_limit, has_upper, upper_limit, include_lower, include_upper, ddof, nan_policy, value, status)
        !! Evaluate native tvar independently by column.
        !! n_obs=size(x,1), n_slices=size(x,2); both extents may be zero.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        integer, intent(in) :: has_lower !! 0 omit lower limit; 1 apply lower_limit
        real(dp), intent(in) :: lower_limit !! lower value bound; ignored when has_lower=0
        integer, intent(in) :: has_upper !! 0 omit upper limit; 1 apply upper_limit
        real(dp), intent(in) :: upper_limit !! upper value bound; ignored when has_upper=0
        integer, intent(in) :: include_lower !! 0 exclude lower endpoint; 1 include
        integer, intent(in) :: include_upper !! 0 exclude upper endpoint; 1 include
        integer, intent(in) :: ddof !! nonnegative divisor adjustment
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject input NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); native statistic per column
        integer, intent(out) :: status !! 0 valid; 1 invalid option; 2 NaN rejected

        call bounded_slices(x,trimmed_kind_var, &
            has_lower,lower_limit,has_upper,upper_limit,include_lower,include_upper,ddof,nan_policy,value,status)
    end subroutine slices_tvar

    pure subroutine slices_tstd( &
        x, has_lower, lower_limit, has_upper, upper_limit, include_lower, include_upper, ddof, nan_policy, value, status)
        !! Evaluate native tstd independently by column.
        !! n_obs=size(x,1), n_slices=size(x,2); both extents may be zero.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        integer, intent(in) :: has_lower !! 0 omit lower limit; 1 apply lower_limit
        real(dp), intent(in) :: lower_limit !! lower value bound; ignored when has_lower=0
        integer, intent(in) :: has_upper !! 0 omit upper limit; 1 apply upper_limit
        real(dp), intent(in) :: upper_limit !! upper value bound; ignored when has_upper=0
        integer, intent(in) :: include_lower !! 0 exclude lower endpoint; 1 include
        integer, intent(in) :: include_upper !! 0 exclude upper endpoint; 1 include
        integer, intent(in) :: ddof !! nonnegative divisor adjustment
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject input NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); native statistic per column
        integer, intent(out) :: status !! 0 valid; 1 invalid option; 2 NaN rejected

        call bounded_slices(x,trimmed_kind_std, &
            has_lower,lower_limit,has_upper,upper_limit,include_lower,include_upper,ddof,nan_policy,value,status)
    end subroutine slices_tstd

    pure subroutine slices_tsem( &
        x, has_lower, lower_limit, has_upper, upper_limit, include_lower, include_upper, ddof, nan_policy, value, status)
        !! Evaluate native tsem independently by column.
        !! n_obs=size(x,1), n_slices=size(x,2); both extents may be zero.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        integer, intent(in) :: has_lower !! 0 omit lower limit; 1 apply lower_limit
        real(dp), intent(in) :: lower_limit !! lower value bound; ignored when has_lower=0
        integer, intent(in) :: has_upper !! 0 omit upper limit; 1 apply upper_limit
        real(dp), intent(in) :: upper_limit !! upper value bound; ignored when has_upper=0
        integer, intent(in) :: include_lower !! 0 exclude lower endpoint; 1 include
        integer, intent(in) :: include_upper !! 0 exclude upper endpoint; 1 include
        integer, intent(in) :: ddof !! nonnegative divisor adjustment
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject input NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); native statistic per column
        integer, intent(out) :: status !! 0 valid; 1 invalid option; 2 NaN rejected

        call bounded_slices(x,trimmed_kind_sem, &
            has_lower,lower_limit,has_upper,upper_limit,include_lower,include_upper,ddof,nan_policy,value,status)
    end subroutine slices_tsem

    pure subroutine slices_tmin( &
        x, has_lower, lower_limit, include_lower, nan_policy, value, status)
        !! Evaluate native tmin independently by column.
        !! n_obs=size(x,1), n_slices=size(x,2); both extents may be zero.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        integer, intent(in) :: has_lower !! 0 omit lower limit; 1 apply lower_limit
        real(dp), intent(in) :: lower_limit !! lower value bound; ignored when has_lower=0
        integer, intent(in) :: include_lower !! 0 exclude lower endpoint; 1 include
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject input NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); native statistic per column
        integer, intent(out) :: status !! 0 valid; 1 invalid option; 2 NaN rejected

        call bounded_slices(x,trimmed_kind_min, &
            has_lower,lower_limit,0,0.0_dp,include_lower,1,0,nan_policy,value,status)
    end subroutine slices_tmin

    pure subroutine slices_tmax( &
        x, has_upper, upper_limit, include_upper, nan_policy, value, status)
        !! Evaluate native tmax independently by column.
        !! n_obs=size(x,1), n_slices=size(x,2); both extents may be zero.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        integer, intent(in) :: has_upper !! 0 omit upper limit; 1 apply upper_limit
        real(dp), intent(in) :: upper_limit !! upper value bound; ignored when has_upper=0
        integer, intent(in) :: include_upper !! 0 exclude upper endpoint; 1 include
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject input NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); native statistic per column
        integer, intent(out) :: status !! 0 valid; 1 invalid option; 2 NaN rejected

        call bounded_slices(x,trimmed_kind_max, &
            0,0.0_dp,has_upper,upper_limit,1,include_upper,0,nan_policy,value,status)
    end subroutine slices_tmax

    pure subroutine bounded_slices(x,stat_kind,has_lower,lower_limit,has_upper,upper_limit, &
            include_lower,include_upper,ddof,nan_policy,value,status)
        !! n_obs=size(x,1), n_slices=size(x,2); zero extents are permitted.
        !! Validate the complete call before allocating any result slice.
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        integer, intent(in) :: stat_kind !! native selector from trimmed_kind_mean to trimmed_kind_max
        integer, intent(in) :: has_lower !! 0 omit lower bound; 1 apply lower_limit
        real(dp), intent(in) :: lower_limit !! lower value bound when active
        integer, intent(in) :: has_upper !! 0 omit upper bound; 1 apply upper_limit
        real(dp), intent(in) :: upper_limit !! upper value bound when active
        integer, intent(in) :: include_lower !! 0 exclude lower endpoint; 1 include
        integer, intent(in) :: include_upper !! 0 exclude upper endpoint; 1 include
        integer, intent(in) :: ddof !! nonnegative divisor adjustment
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject input NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); native statistics
        integer, intent(out) :: status !! 0 valid; 1 invalid option; 2 NaN rejected
        character(len=9) :: policy
        logical :: inclusive(2)
        integer :: i

        status = 1
        if (stat_kind < trimmed_kind_mean .or. stat_kind > trimmed_kind_max) return
        if (ddof < 0) return
        if (has_lower < 0 .or. has_lower > 1 .or. has_upper < 0 .or. has_upper > 1) return
        if (include_lower < 0 .or. include_lower > 1) return
        if (include_upper < 0 .or. include_upper > 1) return
        call prepare_slices(x,nan_policy,policy,status)
        if (status /= 0) return
        inclusive = [include_lower == 1,include_upper == 1]
        allocate(value(size(x,2)))
        do i=1,size(x,2)
            value(i) = bounded_slice(x(:,i),stat_kind,has_lower,lower_limit,has_upper,upper_limit, &
                inclusive,ddof,policy)
        end do
    end subroutine bounded_slices

    pure function bounded_slice(x,stat_kind,has_lower,lower_limit,has_upper,upper_limit, &
            inclusive,ddof,policy) result(value)
        !! n=size(x); n=0 is permitted and gives a numerical NaN.
        real(dp), intent(in) :: x(:) !! shape (n); one observation slice
        integer, intent(in) :: stat_kind !! validated native statistic selector
        integer, intent(in) :: has_lower !! validated flag for lower bound
        real(dp), intent(in) :: lower_limit !! lower value bound when active
        integer, intent(in) :: has_upper !! validated flag for upper bound
        real(dp), intent(in) :: upper_limit !! upper value bound when active
        logical, intent(in) :: inclusive(2) !! include lower_limit and upper endpoints, respectively
        integer, intent(in) :: ddof !! validated nonnegative divisor adjustment
        character(len=*), intent(in) :: policy !! safe native propagation or omission policy
        real(dp) :: value

        if (has_lower == 1 .and. has_upper == 1) then
            value = trimmed_stat_vector(x,stat_kind,lower_limit,upper_limit,inclusive,ddof,policy)
        else if (has_lower == 1) then
            value = trimmed_stat_vector(x,stat_kind,lower_limit=lower_limit,inclusive=inclusive, &
                ddof=ddof,nan_policy=policy)
        else if (has_upper == 1) then
            value = trimmed_stat_vector(x,stat_kind,upper_limit=upper_limit,inclusive=inclusive, &
                ddof=ddof,nan_policy=policy)
        else
            value = trimmed_stat_vector(x,stat_kind,inclusive=inclusive,ddof=ddof,nan_policy=policy)
        end if
    end function bounded_slice

    pure subroutine prepare_slices(x,nan_policy,policy,status)
        !! n_obs=size(x,1), n_slices=size(x,2); both may be zero.
        !! Validate the complete call before producing any output slice.
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject NaNs
        character(len=9), intent(out) :: policy !! safe native policy; never raise
        integer, intent(out) :: status !! 0 valid; 1 invalid policy; 2 NaN rejected

        status = 1
        policy = 'propagate'
        if (nan_policy < 0 .or. nan_policy > 2) return
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x))) then
                status = 2
                return
            end if
        end if
        if (nan_policy == 1) policy = 'omit'
        status = 0
    end subroutine prepare_slices

end module scifort_descriptive_slices_bridge
