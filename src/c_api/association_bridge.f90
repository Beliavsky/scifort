! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_association_bridge
    use, intrinsic :: iso_fortran_env, only : int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_random, only : rng_state
    use scifort_association_extended, only : kendalltau, weightedtau, pointbiserialr, &
        linregress, theilslopes, siegelslopes, brunnermunzel, somersd, spearmanrho, &
        chatterjeexi, page_trend_test, association_result, linregress_result, &
        theilslopes_result, siegelslopes_result, somersd_result, page_trend_result
    implicit none
    private
    public :: slices_kendalltau
    public :: slices_weightedtau
    public :: slices_pointbiserialr
    public :: slices_linregress
    public :: slices_theilslopes
    public :: slices_siegelslopes
    public :: slices_brunnermunzel
    public :: slices_somersd
    public :: slices_somersd_table
    public :: slices_spearmanrho
    public :: slices_spearmanrho_random
    public :: slices_chatterjeexi
    public :: slices_chatterjeexi_random
    public :: slices_page_trend_test
contains

    subroutine slices_kendalltau( &
        x, y, method_code, variant_code, alternative_code, &
        nan_policy, statistic, pvalue, native_status, status)
        !! Evaluate native kendalltau independently in increasing column order.
        !! Empty observation extents produce native numerical NaNs; empty batches are valid.
        !! @dimension n_obs = size(x,1)
        !! @require n_obs >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); first observations by column
        real(dp), intent(in) :: y(:, :) !! shape (n_obs,n_slices); second observations by column
        integer, intent(in) :: method_code !! method enumeration; see per-method contract
        integer, intent(in) :: variant_code !! 0 Kendall b; 1 Kendall c
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native association/test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native p-value
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 primary estimate available; 1 primary NaN
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        type(association_result) :: r
        integer :: i, ns
        real(dp), allocatable :: a(:), b(:)
        logical, allocatable :: keep(:)

        status = 1
        ns = size(x,2)
        if (nan_policy < 0 .or. nan_policy > 2) return
        if (size(y,2) /= ns) return
        if (size(y,1) /= size(x,1)) return
        if (size(x,1) > huge(0)/2) return
        if (size(x,1) > 46341) return
        if (alternative_code < 0 .or. alternative_code > 2) return
        if (method_code < 0 .or. method_code > 2) return
        if (variant_code < 0 .or. variant_code > 1) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x)) .or. any(ieee_is_nan(y))) return
        end if
        allocate(statistic(ns))
        statistic = quiet_nan(0.0_dp)
        allocate(pvalue(ns))
        pvalue = quiet_nan(0.0_dp)
        allocate(native_status(ns))
        native_status = 1
        do i=1,ns
            a = x(:,i)
            b = y(:,i)
            if (nan_policy == 1) then
                keep = .not. (ieee_is_nan(a) .or. ieee_is_nan(b))
                a = pack(a,keep)
                b = pack(b,keep)
            end if
            r = kendalltau(a,b,trim(kendall_method(method_code)),variant_name(variant_code), &
                alternative_name(alternative_code))
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            native_status(i) = merge(1,0,ieee_is_nan(statistic(i)))
        end do
        status = 0
    end subroutine slices_kendalltau

    subroutine slices_weightedtau( &
        x, y, importance, rank_code, weigher_code, &
        additive, nan_policy, statistic, pvalue, native_status, &
        status)
        !! Evaluate native weightedtau independently in increasing column order.
        !! Empty observation extents produce native numerical NaNs; empty batches are valid.
        !! @dimension n_obs = size(x,1)
        !! @require n_obs >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); first observations by column
        real(dp), intent(in) :: y(:, :) !! shape (n_obs,n_slices); second observations by column
        real(dp), intent(in) :: importance(:, :) !! shape (n_obs,n_slices); external importance scores; used only with rank_code=3
        integer, intent(in) :: rank_code !! 0 average; 1 decreasing lexicographic; 2 index; 3 external scores
        integer, intent(in) :: weigher_code !! 0 hyperbolic; 1 uniform; 2 inverse-square
        integer, intent(in) :: additive !! 0 multiply; 1 add exchange weights
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject; 3 native ordering, weighted tau only
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native association/test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native p-value; weighted tau always NaN
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 primary estimate available; 1 primary NaN
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        type(association_result) :: r
        integer :: i, ns
        real(dp), allocatable :: a(:), b(:)
        logical, allocatable :: keep(:)
        real(dp), allocatable :: scores(:)

        status = 1
        ns = size(x,2)
        if (nan_policy < 0 .or. nan_policy > 3) return
        if (size(y,2) /= ns) return
        if (size(y,1) /= size(x,1)) return
        if (size(x,1) > huge(0)/2) return
        if (size(importance,1) /= size(x,1) .or. size(importance,2) /= ns) return
        if (rank_code < 0 .or. rank_code > 3) return
        if (weigher_code < 0 .or. weigher_code > 2) return
        if (additive < 0 .or. additive > 1) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x)) .or. any(ieee_is_nan(y))) return
            if (rank_code == 3 .and. any(ieee_is_nan(importance))) return
        end if
        allocate(statistic(ns))
        statistic = quiet_nan(0.0_dp)
        allocate(pvalue(ns))
        pvalue = quiet_nan(0.0_dp)
        allocate(native_status(ns))
        native_status = 1
        do i=1,ns
            a = x(:,i)
            b = y(:,i)
            scores = importance(:,i)
            if (nan_policy == 1) then
                keep = .not. (ieee_is_nan(a) .or. ieee_is_nan(b))
                if (rank_code == 3) keep = keep .and. .not. ieee_is_nan(scores)
                scores = pack(scores,keep)
                a = pack(a,keep)
                b = pack(b,keep)
            end if
            if (nan_policy == 0) then
                if (any(ieee_is_nan(a)) .or. any(ieee_is_nan(b))) cycle
                if (rank_code == 3 .and. any(ieee_is_nan(scores))) cycle
            end if
            if (rank_code == 3) then
                r = weightedtau(a,b,scores,selected_weigher,additive == 1)
            else
                r = weightedtau(a,b,selected_weigher,additive == 1,trim(rank_name(rank_code)))
            end if
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            native_status(i) = merge(1,0,ieee_is_nan(statistic(i)))
        end do
        status = 0
    contains
        function selected_weigher(rank) result(weight)
            integer, intent(in) :: rank !! zero-based nonnegative importance rank
            real(dp) :: weight
            weight = 1.0_dp/(real(rank,dp)+1.0_dp)
            if (weigher_code == 1) weight = 1.0_dp
            if (weigher_code == 2) weight = weight**2
        end function selected_weigher
    end subroutine slices_weightedtau

    subroutine slices_pointbiserialr( &
        x, y, nan_policy, statistic, pvalue, &
        native_status, status)
        !! Evaluate native pointbiserialr independently in increasing column order.
        !! Empty observation extents produce native numerical NaNs; empty batches are valid.
        !! @dimension n_obs = size(x,1)
        !! @require n_obs >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); first observations by column
        real(dp), intent(in) :: y(:, :) !! shape (n_obs,n_slices); second observations by column
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native association/test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native p-value
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 primary estimate available; 1 primary NaN
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        type(association_result) :: r
        integer :: i, ns
        real(dp), allocatable :: a(:), b(:)
        logical, allocatable :: keep(:)

        status = 1
        ns = size(x,2)
        if (nan_policy < 0 .or. nan_policy > 2) return
        if (size(y,2) /= ns) return
        if (size(y,1) /= size(x,1)) return
        if (size(x,1) > huge(0)/2) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x)) .or. any(ieee_is_nan(y))) return
        end if
        allocate(statistic(ns))
        statistic = quiet_nan(0.0_dp)
        allocate(pvalue(ns))
        pvalue = quiet_nan(0.0_dp)
        allocate(native_status(ns))
        native_status = 1
        do i=1,ns
            a = x(:,i)
            b = y(:,i)
            if (nan_policy == 1) then
                keep = .not. (ieee_is_nan(a) .or. ieee_is_nan(b))
                a = pack(a,keep)
                b = pack(b,keep)
            end if
            r = pointbiserialr(a,b)
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            native_status(i) = merge(1,0,ieee_is_nan(statistic(i)))
        end do
        status = 0
    end subroutine slices_pointbiserialr

    subroutine slices_linregress( &
        x, y, alternative_code, nan_policy, slope, &
        intercept, rvalue, pvalue, stderr, intercept_stderr, &
        native_status, status)
        !! Evaluate native linregress independently in increasing column order.
        !! Empty observation extents produce native numerical NaNs; empty batches are valid.
        !! @dimension n_obs = size(x,1)
        !! @require n_obs >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); first observations by column
        real(dp), intent(in) :: y(:, :) !! shape (n_obs,n_slices); second observations by column
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject NaNs
        real(dp), allocatable, intent(out) :: slope(:) !! shape (n_slices); estimated line slope
        real(dp), allocatable, intent(out) :: intercept(:) !! shape (n_slices); estimated line intercept
        real(dp), allocatable, intent(out) :: rvalue(:) !! shape (n_slices); Pearson correlation coefficient
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native p-value
        real(dp), allocatable, intent(out) :: stderr(:) !! shape (n_slices); slope standard error
        real(dp), allocatable, intent(out) :: intercept_stderr(:) !! shape (n_slices); intercept standard error
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 primary estimate available; 1 primary NaN
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        type(linregress_result) :: r
        integer :: i, ns
        real(dp), allocatable :: a(:), b(:)
        logical, allocatable :: keep(:)

        status = 1
        ns = size(x,2)
        if (nan_policy < 0 .or. nan_policy > 2) return
        if (size(y,2) /= ns) return
        if (size(y,1) /= size(x,1)) return
        if (size(x,1) > huge(0)/2) return
        if (alternative_code < 0 .or. alternative_code > 2) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x)) .or. any(ieee_is_nan(y))) return
        end if
        allocate(slope(ns))
        slope = quiet_nan(0.0_dp)
        allocate(intercept(ns))
        intercept = quiet_nan(0.0_dp)
        allocate(rvalue(ns))
        rvalue = quiet_nan(0.0_dp)
        allocate(pvalue(ns))
        pvalue = quiet_nan(0.0_dp)
        allocate(stderr(ns))
        stderr = quiet_nan(0.0_dp)
        allocate(intercept_stderr(ns))
        intercept_stderr = quiet_nan(0.0_dp)
        allocate(native_status(ns))
        native_status = 1
        do i=1,ns
            a = x(:,i)
            b = y(:,i)
            if (nan_policy == 1) then
                keep = .not. (ieee_is_nan(a) .or. ieee_is_nan(b))
                a = pack(a,keep)
                b = pack(b,keep)
            end if
            r = linregress(a,b,alternative_name(alternative_code))
            slope(i) = r%slope
            intercept(i) = r%intercept
            rvalue(i) = r%rvalue
            pvalue(i) = r%pvalue
            stderr(i) = r%stderr
            intercept_stderr(i) = r%intercept_stderr
            native_status(i) = merge(1,0,ieee_is_nan(slope(i)))
        end do
        status = 0
    end subroutine slices_linregress

    subroutine slices_theilslopes( &
        x, y, alpha, method_code, nan_policy, &
        slope, intercept, low_slope, high_slope, native_status, &
        status)
        !! Evaluate native theilslopes independently in increasing column order.
        !! Empty observation extents produce native numerical NaNs; empty batches are valid.
        !! @dimension n_obs = size(x,1)
        !! @require n_obs >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); first observations by column
        real(dp), intent(in) :: y(:, :) !! shape (n_obs,n_slices); second observations by column
        real(dp), intent(in) :: alpha !! confidence degree strictly between zero and one
        integer, intent(in) :: method_code !! method enumeration; see per-method contract
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject NaNs
        real(dp), allocatable, intent(out) :: slope(:) !! shape (n_slices); estimated line slope
        real(dp), allocatable, intent(out) :: intercept(:) !! shape (n_slices); estimated line intercept
        real(dp), allocatable, intent(out) :: low_slope(:) !! shape (n_slices); lower slope confidence limit
        real(dp), allocatable, intent(out) :: high_slope(:) !! shape (n_slices); upper slope confidence limit
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 primary estimate available; 1 primary NaN
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        type(theilslopes_result) :: r
        integer :: i, ns
        real(dp), allocatable :: a(:), b(:)
        logical, allocatable :: keep(:)

        status = 1
        ns = size(x,2)
        if (nan_policy < 0 .or. nan_policy > 2) return
        if (size(y,2) /= ns) return
        if (size(y,1) /= size(x,1)) return
        if (size(x,1) > huge(0)/2) return
        if (size(x,1) > 1023) return
        if (method_code < 0 .or. method_code > 1) return
        if (.not. ieee_is_finite(alpha)) return
        if (alpha <= 0.0_dp .or. alpha >= 1.0_dp) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x)) .or. any(ieee_is_nan(y))) return
        end if
        allocate(slope(ns))
        slope = quiet_nan(0.0_dp)
        allocate(intercept(ns))
        intercept = quiet_nan(0.0_dp)
        allocate(low_slope(ns))
        low_slope = quiet_nan(0.0_dp)
        allocate(high_slope(ns))
        high_slope = quiet_nan(0.0_dp)
        allocate(native_status(ns))
        native_status = 1
        do i=1,ns
            a = x(:,i)
            b = y(:,i)
            if (nan_policy == 1) then
                keep = .not. (ieee_is_nan(a) .or. ieee_is_nan(b))
                a = pack(a,keep)
                b = pack(b,keep)
            end if
            r = theilslopes(b,a,alpha,trim(theil_method(method_code)))
            slope(i) = r%slope
            intercept(i) = r%intercept
            low_slope(i) = r%low_slope
            high_slope(i) = r%high_slope
            native_status(i) = merge(1,0,ieee_is_nan(slope(i)))
        end do
        status = 0
    end subroutine slices_theilslopes

    subroutine slices_siegelslopes( &
        x, y, method_code, nan_policy, slope, &
        intercept, native_status, status)
        !! Evaluate native siegelslopes independently in increasing column order.
        !! Empty observation extents produce native numerical NaNs; empty batches are valid.
        !! @dimension n_obs = size(x,1)
        !! @require n_obs >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); first observations by column
        real(dp), intent(in) :: y(:, :) !! shape (n_obs,n_slices); second observations by column
        integer, intent(in) :: method_code !! method enumeration; see per-method contract
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject NaNs
        real(dp), allocatable, intent(out) :: slope(:) !! shape (n_slices); estimated line slope
        real(dp), allocatable, intent(out) :: intercept(:) !! shape (n_slices); estimated line intercept
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 primary estimate available; 1 primary NaN
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        type(siegelslopes_result) :: r
        integer :: i, ns
        real(dp), allocatable :: a(:), b(:)
        logical, allocatable :: keep(:)

        status = 1
        ns = size(x,2)
        if (nan_policy < 0 .or. nan_policy > 2) return
        if (size(y,2) /= ns) return
        if (size(y,1) /= size(x,1)) return
        if (size(x,1) > huge(0)/2) return
        if (method_code < 0 .or. method_code > 1) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x)) .or. any(ieee_is_nan(y))) return
        end if
        allocate(slope(ns))
        slope = quiet_nan(0.0_dp)
        allocate(intercept(ns))
        intercept = quiet_nan(0.0_dp)
        allocate(native_status(ns))
        native_status = 1
        do i=1,ns
            a = x(:,i)
            b = y(:,i)
            if (nan_policy == 1) then
                keep = .not. (ieee_is_nan(a) .or. ieee_is_nan(b))
                a = pack(a,keep)
                b = pack(b,keep)
            end if
            r = siegelslopes(b,a,trim(siegel_method(method_code)))
            slope(i) = r%slope
            intercept(i) = r%intercept
            native_status(i) = merge(1,0,ieee_is_nan(slope(i)))
        end do
        status = 0
    end subroutine slices_siegelslopes

    subroutine slices_brunnermunzel( &
        x, y, alternative_code, distribution_code, nan_policy, &
        statistic, pvalue, native_status, status)
        !! Evaluate native brunnermunzel independently in increasing column order.
        !! Empty observation extents produce native numerical NaNs; empty batches are valid.
        !! @dimension n_x = size(x,1)
        !! @require n_x >= 0
        !! @dimension n_y = size(y,1)
        !! @require n_y >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_x,n_slices); first observations by column
        real(dp), intent(in) :: y(:, :) !! shape (n_y,n_slices); second observations by column
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: distribution_code !! 0 Student t; 1 normal
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native association/test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native p-value
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 primary estimate available; 1 primary NaN
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        type(association_result) :: r
        integer :: i, ns
        real(dp), allocatable :: a(:), b(:)
        logical, allocatable :: keep(:)

        status = 1
        ns = size(x,2)
        if (nan_policy < 0 .or. nan_policy > 2) return
        if (size(y,2) /= ns) return
        if (size(x,1) > huge(0)/2) return
        if (size(y,1) > huge(0)/2-size(x,1)) return
        if (int(size(x,1),int64)*int(size(y,1),int64) > int(huge(0),int64)) return
        if (alternative_code < 0 .or. alternative_code > 2) return
        if (distribution_code < 0 .or. distribution_code > 1) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x)) .or. any(ieee_is_nan(y))) return
        end if
        allocate(statistic(ns))
        statistic = quiet_nan(0.0_dp)
        allocate(pvalue(ns))
        pvalue = quiet_nan(0.0_dp)
        allocate(native_status(ns))
        native_status = 1
        do i=1,ns
            a = x(:,i)
            b = y(:,i)
            if (nan_policy == 1) then
                a = pack(a,.not. ieee_is_nan(a))
                b = pack(b,.not. ieee_is_nan(b))
            end if
            r = brunnermunzel(a,b,alternative_name(alternative_code),trim(distribution_name(distribution_code)))
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            native_status(i) = merge(1,0,ieee_is_nan(statistic(i)))
        end do
        status = 0
    end subroutine slices_brunnermunzel

    subroutine slices_somersd( &
        x, y, alternative_code, nan_policy, statistic, &
        pvalue, correlation, native_status, status)
        !! Evaluate native somersd independently in increasing column order.
        !! Empty observation extents produce native numerical NaNs; empty batches are valid.
        !! @dimension n_obs = size(x,1)
        !! @require n_obs >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); first observations by column
        real(dp), intent(in) :: y(:, :) !! shape (n_obs,n_slices); second observations by column
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native association/test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native p-value
        real(dp), allocatable, intent(out) :: correlation(:) !! shape (n_slices); alias of the native Somers D statistic
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 primary estimate available; 1 primary NaN
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        type(somersd_result) :: r
        integer :: i, ns
        real(dp), allocatable :: a(:), b(:)
        logical, allocatable :: keep(:)

        status = 1
        ns = size(x,2)
        if (nan_policy < 0 .or. nan_policy > 2) return
        if (size(y,2) /= ns) return
        if (size(y,1) /= size(x,1)) return
        if (size(x,1) > huge(0)/2) return
        if (size(x,1) > 46340) return
        if (alternative_code < 0 .or. alternative_code > 2) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x)) .or. any(ieee_is_nan(y))) return
        end if
        allocate(statistic(ns))
        statistic = quiet_nan(0.0_dp)
        allocate(pvalue(ns))
        pvalue = quiet_nan(0.0_dp)
        allocate(correlation(ns))
        correlation = quiet_nan(0.0_dp)
        allocate(native_status(ns))
        native_status = 1
        do i=1,ns
            a = x(:,i)
            b = y(:,i)
            if (nan_policy == 1) then
                keep = .not. (ieee_is_nan(a) .or. ieee_is_nan(b))
                a = pack(a,keep)
                b = pack(b,keep)
            end if
            r = somersd(a,b,alternative_name(alternative_code))
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            correlation(i) = r%correlation
            native_status(i) = merge(1,0,ieee_is_nan(statistic(i)))
        end do
        status = 0
    end subroutine slices_somersd

    subroutine slices_somersd_table( &
        table, alternative_code, nan_policy, statistic, pvalue, &
        correlation, native_status, status)
        !! Evaluate native somersd_table independently in increasing column order.
        !! Empty observation extents produce native numerical NaNs; empty batches are valid.
        !! @dimension n_rows = size(table,1)
        !! @require n_rows >= 0
        !! @dimension n_cols = size(table,2)
        !! @require n_cols >= 0
        !! @dimension n_slices = size(table,3)
        !! @require n_slices >= 0
        real(dp), intent(in) :: table(:, :, :) !! shape (n_rows,n_cols,n_slices); nonnegative integer-valued counts
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native association/test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native p-value
        real(dp), allocatable, intent(out) :: correlation(:) !! shape (n_slices); alias of the native Somers D statistic
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 primary estimate available; 1 primary NaN
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        type(somersd_result) :: r
        integer :: i, ns

        status = 1
        ns = size(table,3)
        if (nan_policy < 0 .or. nan_policy > 2) return
        if (alternative_code < 0 .or. alternative_code > 2) return
        if (int(size(table,1),int64)*int(size(table,2),int64) > int(huge(0),int64)) return
        if (any(ieee_is_finite(table) .and. table > real(huge(0),dp))) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(table))) return
        end if
        allocate(statistic(ns))
        statistic = quiet_nan(0.0_dp)
        allocate(pvalue(ns))
        pvalue = quiet_nan(0.0_dp)
        allocate(correlation(ns))
        correlation = quiet_nan(0.0_dp)
        allocate(native_status(ns))
        native_status = 1
        do i=1,ns
            ! Counts are not observations: omission never changes table margins.
            if (any(.not. ieee_is_finite(table(:,:,i)))) cycle
            r = somersd(table(:,:,i),alternative_name(alternative_code))
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            correlation(i) = r%correlation
            native_status(i) = merge(1,0,ieee_is_nan(statistic(i)))
        end do
        status = 0
    end subroutine slices_somersd_table

    subroutine slices_spearmanrho( &
        x, y, alternative_code, nan_policy, statistic, &
        pvalue, native_status, status)
        !! Evaluate native spearmanrho independently in increasing column order.
        !! Empty observation extents produce native numerical NaNs; empty batches are valid.
        !! @dimension n_obs = size(x,1)
        !! @require n_obs >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); first observations by column
        real(dp), intent(in) :: y(:, :) !! shape (n_obs,n_slices); second observations by column
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native association/test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native p-value
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 primary estimate available; 1 primary NaN
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        type(association_result) :: r
        integer :: i, ns
        real(dp), allocatable :: a(:), b(:)
        logical, allocatable :: keep(:)

        status = 1
        ns = size(x,2)
        if (nan_policy < 0 .or. nan_policy > 2) return
        if (size(y,2) /= ns) return
        if (size(y,1) /= size(x,1)) return
        if (size(x,1) > huge(0)/2) return
        if (alternative_code < 0 .or. alternative_code > 2) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x)) .or. any(ieee_is_nan(y))) return
        end if
        allocate(statistic(ns))
        statistic = quiet_nan(0.0_dp)
        allocate(pvalue(ns))
        pvalue = quiet_nan(0.0_dp)
        allocate(native_status(ns))
        native_status = 1
        do i=1,ns
            a = x(:,i)
            b = y(:,i)
            if (nan_policy == 1) then
                keep = .not. (ieee_is_nan(a) .or. ieee_is_nan(b))
                a = pack(a,keep)
                b = pack(b,keep)
            end if
            r = spearmanrho(a,b,alternative_name(alternative_code))
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            native_status(i) = merge(1,0,ieee_is_nan(statistic(i)))
        end do
        status = 0
    end subroutine slices_spearmanrho

    subroutine slices_spearmanrho_random( &
        x, y, state, method_code, alternative_code, &
        n_resamples, nan_policy, statistic, pvalue, native_status, &
        status)
        !! Evaluate native spearmanrho_random independently in increasing column order.
        !! Empty observation extents produce native numerical NaNs; empty batches are valid.
        !! @dimension n_obs = size(x,1)
        !! @require n_obs >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); first observations by column
        real(dp), intent(in) :: y(:, :) !! shape (n_obs,n_slices); second observations by column
        type(rng_state), intent(inout) :: state !! explicit RNG state; committed only on successful transport
        integer, intent(in) :: method_code !! method enumeration; see per-method contract
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: n_resamples !! random/exact draw budget, 1 through INT_MAX-1
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native association/test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native p-value
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 primary estimate available; 1 primary NaN
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        type(association_result) :: r
        integer :: i, ns
        real(dp), allocatable :: a(:), b(:)
        logical, allocatable :: keep(:)
        type(rng_state) :: trial

        status = 1
        ns = size(x,2)
        if (nan_policy < 0 .or. nan_policy > 2) return
        if (size(y,2) /= ns) return
        if (size(y,1) /= size(x,1)) return
        if (size(x,1) > huge(0)/2) return
        if (alternative_code < 0 .or. alternative_code > 2) return
        if (n_resamples < 1 .or. n_resamples == huge(0)) return
        if (method_code < 1 .or. method_code > 2) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x)) .or. any(ieee_is_nan(y))) return
        end if
        allocate(statistic(ns))
        statistic = quiet_nan(0.0_dp)
        allocate(pvalue(ns))
        pvalue = quiet_nan(0.0_dp)
        allocate(native_status(ns))
        native_status = 1
        trial = state
        do i=1,ns
            a = x(:,i)
            b = y(:,i)
            if (nan_policy == 1) then
                keep = .not. (ieee_is_nan(a) .or. ieee_is_nan(b))
                a = pack(a,keep)
                b = pack(b,keep)
            end if
            r = spearmanrho(a,b,alternative_name(alternative_code), &
                trim(spearman_method(method_code)),trial,n_resamples)
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            native_status(i) = merge(1,0,ieee_is_nan(statistic(i)))
        end do
        state = trial
        status = 0
    end subroutine slices_spearmanrho_random

    subroutine slices_chatterjeexi( &
        x, y, y_continuous, nan_policy, statistic, &
        pvalue, native_status, status)
        !! Evaluate native chatterjeexi independently in increasing column order.
        !! Empty observation extents produce native numerical NaNs; empty batches are valid.
        !! @dimension n_obs = size(x,1)
        !! @require n_obs >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); first observations by column
        real(dp), intent(in) :: y(:, :) !! shape (n_obs,n_slices); second observations by column
        integer, intent(in) :: y_continuous !! 0 general-y variance; 1 continuous-y variance
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native association/test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native p-value
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 primary estimate available; 1 primary NaN
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        type(association_result) :: r
        integer :: i, ns
        real(dp), allocatable :: a(:), b(:)
        logical, allocatable :: keep(:)

        status = 1
        ns = size(x,2)
        if (nan_policy < 0 .or. nan_policy > 2) return
        if (size(y,2) /= ns) return
        if (size(y,1) /= size(x,1)) return
        if (size(x,1) > huge(0)/2) return
        if (y_continuous < 0 .or. y_continuous > 1) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x)) .or. any(ieee_is_nan(y))) return
        end if
        allocate(statistic(ns))
        statistic = quiet_nan(0.0_dp)
        allocate(pvalue(ns))
        pvalue = quiet_nan(0.0_dp)
        allocate(native_status(ns))
        native_status = 1
        do i=1,ns
            a = x(:,i)
            b = y(:,i)
            if (nan_policy == 1) then
                keep = .not. (ieee_is_nan(a) .or. ieee_is_nan(b))
                a = pack(a,keep)
                b = pack(b,keep)
            end if
            r = chatterjeexi(a,b,y_continuous == 1)
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            native_status(i) = merge(1,0,ieee_is_nan(statistic(i)))
        end do
        status = 0
    end subroutine slices_chatterjeexi

    subroutine slices_chatterjeexi_random( &
        x, y, state, y_continuous, n_resamples, &
        nan_policy, statistic, pvalue, native_status, status)
        !! Evaluate native chatterjeexi_random independently in increasing column order.
        !! Empty observation extents produce native numerical NaNs; empty batches are valid.
        !! @dimension n_obs = size(x,1)
        !! @require n_obs >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); first observations by column
        real(dp), intent(in) :: y(:, :) !! shape (n_obs,n_slices); second observations by column
        type(rng_state), intent(inout) :: state !! explicit RNG state; committed only on successful transport
        integer, intent(in) :: y_continuous !! 0 general-y variance; 1 continuous-y variance
        integer, intent(in) :: n_resamples !! random/exact draw budget, 1 through INT_MAX-1
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native association/test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native p-value
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 primary estimate available; 1 primary NaN
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        type(association_result) :: r
        integer :: i, ns
        real(dp), allocatable :: a(:), b(:)
        logical, allocatable :: keep(:)
        type(rng_state) :: trial

        status = 1
        ns = size(x,2)
        if (nan_policy < 0 .or. nan_policy > 2) return
        if (size(y,2) /= ns) return
        if (size(y,1) /= size(x,1)) return
        if (size(x,1) > huge(0)/2) return
        if (y_continuous < 0 .or. y_continuous > 1) return
        if (n_resamples < 1 .or. n_resamples == huge(0)) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x)) .or. any(ieee_is_nan(y))) return
        end if
        allocate(statistic(ns))
        statistic = quiet_nan(0.0_dp)
        allocate(pvalue(ns))
        pvalue = quiet_nan(0.0_dp)
        allocate(native_status(ns))
        native_status = 1
        trial = state
        do i=1,ns
            a = x(:,i)
            b = y(:,i)
            if (nan_policy == 1) then
                keep = .not. (ieee_is_nan(a) .or. ieee_is_nan(b))
                a = pack(a,keep)
                b = pack(b,keep)
            end if
            r = chatterjeexi(a,b,y_continuous == 1,"permutation",trial,n_resamples)
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            native_status(i) = merge(1,0,ieee_is_nan(statistic(i)))
        end do
        state = trial
        status = 0
    end subroutine slices_chatterjeexi_random

    subroutine slices_page_trend_test( &
        data, predicted_ranks, ranked, method_code, nan_policy, &
        statistic, pvalue, used_method, native_status, status)
        !! Evaluate native page_trend_test independently in increasing column order.
        !! Empty observation extents produce native numerical NaNs; empty batches are valid.
        !! @dimension n_subjects = size(data,1)
        !! @require n_subjects >= 0
        !! @dimension n_treatments = size(data,2)
        !! @require n_treatments >= 0
        !! @dimension n_slices = size(data,3)
        !! @require n_slices >= 0
        real(dp), intent(in) :: data(:, :, :) !! shape (n_subjects,n_treatments,n_slices); subject by treatment matrices
        integer, intent(in) :: predicted_ranks(:) !! shape (n_treatments); shared permutation of 1 through n_treatments
        integer, intent(in) :: ranked !! 0 rank rows; 1 data already ranked
        integer, intent(in) :: method_code !! method enumeration; see per-method contract
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native association/test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native p-value
        integer, allocatable, intent(out) :: used_method(:) !! shape (n_slices); 0 invalid; 1 exact; 2 asymptotic
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 primary estimate available; 1 primary NaN
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        type(page_trend_result) :: r
        integer :: i, ns
        real(dp), allocatable :: sample(:, :)
        integer :: j, k, nr

        status = 1
        ns = size(data,3)
        if (nan_policy < 0 .or. nan_policy > 2) return
        if (size(predicted_ranks) /= size(data,2)) return
        if (method_code < 0 .or. method_code > 2) return
        if (ranked < 0 .or. ranked > 1) return
        if (.not. page_integer_safe(size(data,1),size(data,2))) return
        do j=1,size(predicted_ranks)
            if (count(predicted_ranks == j) /= 1) return
        end do
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(data))) return
        end if
        allocate(statistic(ns))
        statistic = quiet_nan(0.0_dp)
        allocate(pvalue(ns))
        pvalue = quiet_nan(0.0_dp)
        allocate(used_method(ns))
        used_method = 0
        allocate(native_status(ns))
        native_status = 1
        do i=1,ns
            if (nan_policy == 1) then
                nr = count(.not. any(ieee_is_nan(data(:,:,i)),dim=2))
                if (allocated(sample)) deallocate(sample)
                allocate(sample(nr,size(data,2)))
                k = 0
                do j=1,size(data,1)
                    if (any(ieee_is_nan(data(j,:,i)))) cycle
                    k = k+1
                    sample(k,:) = data(j,:,i)
                end do
            else
                sample = data(:,:,i)
            end if
            r = page_trend_test(sample,ranked == 1,predicted_ranks,trim(kendall_method(method_code)))
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            if (r%method == "exact") used_method(i) = 1
            if (r%method == "asymptotic") used_method(i) = 2
            native_status(i) = merge(1,0,ieee_is_nan(statistic(i)))
        end do
        status = 0
    end subroutine slices_page_trend_test

    pure function page_integer_safe(m,n) result(valid)
        integer, intent(in) :: m !! original subject capacity, nonnegative
        integer, intent(in) :: n !! treatment capacity, nonnegative
        logical :: valid
        integer(int64) :: product, factor, factors(5)
        integer :: i
        valid = .false.
        if (m < 0 .or. n < 0 .or. n > 46340) return
        if (m < 2 .or. n < 3) then
            valid = .true.
            return
        end if
        factors = [int(m,int64),int(n,int64),int(n,int64), &
            int(n+1,int64),int(n,int64)**2-1_int64]
        product = 1_int64
        do i=1,size(factors)
            factor = factors(i)
            if (product > int(huge(0),int64)/factor) return
            product = product*factor
        end do
        valid = .true.
    end function page_integer_safe

    pure function alternative_name(code) result(name)
        integer, intent(in) :: code !! validated method enumeration
        character(len=9) :: name
        name = "two-sided"
        if (code == 1) name = "less"
        if (code == 2) name = "greater"
    end function alternative_name

    pure function kendall_method(code) result(name)
        integer, intent(in) :: code !! validated method enumeration
        character(len=10) :: name
        name = "auto"
        if (code == 1) name = "exact"
        if (code == 2) name = "asymptotic"
    end function kendall_method

    pure function variant_name(code) result(name)
        integer, intent(in) :: code !! validated method enumeration
        character(len=1) :: name
        name = "b"
        if (code == 1) name = "c"
    end function variant_name

    pure function theil_method(code) result(name)
        integer, intent(in) :: code !! validated method enumeration
        character(len=8) :: name
        name = "separate"
        if (code == 1) name = "joint"
    end function theil_method

    pure function siegel_method(code) result(name)
        integer, intent(in) :: code !! validated method enumeration
        character(len=12) :: name
        name = "hierarchical"
        if (code == 1) name = "separate"
    end function siegel_method

    pure function rank_name(code) result(name)
        integer, intent(in) :: code !! validated method enumeration
        character(len=13) :: name
        name = "average"
        if (code == 1) name = "lexicographic"
        if (code == 2) name = "index"
    end function rank_name

    pure function distribution_name(code) result(name)
        integer, intent(in) :: code !! validated method enumeration
        character(len=6) :: name
        name = "t"
        if (code == 1) name = "normal"
    end function distribution_name

    pure function spearman_method(code) result(name)
        integer, intent(in) :: code !! validated method enumeration
        character(len=11) :: name
        name = "asymptotic"
        if (code == 1) name = "permutation"
        if (code == 2) name = "monte_carlo"
    end function spearman_method
end module scifort_association_bridge
