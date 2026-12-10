! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_contingency_bridge
    use, intrinsic :: iso_fortran_env, only : int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_contingency_meta, only : binomtest, barnard_exact, boschloo_exact, &
        odds_ratio, native_relative_risk => relative_risk, association, margins, &
        combine_pvalues, false_discovery_control, binomtest_result, exact_2x2_result, &
        odds_ratio_result, relative_risk_result, combined_pvalue_result, confidence_interval
    implicit none
    private
    public :: slices_binomtest
    public :: slices_binomtest_proportion_ci
    public :: slices_barnard_exact
    public :: slices_boschloo_exact
    public :: slices_odds_ratio
    public :: slices_odds_ratio_confidence_interval
    public :: slices_relative_risk
    public :: slices_relative_risk_confidence_interval
    public :: slices_association
    public :: slices_margins_real
    public :: slices_margins_integer
    public :: slices_combine_pvalues
    public :: slices_false_discovery_control
contains

    subroutine slices_binomtest( &
        k, n, p, alternative_code, statistic, &
        pvalue, native_status, status)
        !! Native binomtest in increasing batch-column order.
        !! @dimension n_slices = size(k)
        !! @require n_slices >= 0
        integer, intent(in) :: k(:) !! shape (n_slices); observed successes
        integer, intent(in) :: n(:) !! shape (n_slices); Bernoulli trial count; at least one
        real(dp), intent(in) :: p(:) !! shape (n_slices); null success probability in [0,1]
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test or effect statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native test p-value
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 available; 1 undefined/invalid numerical result
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch
        integer :: i, ns
        type(binomtest_result) :: r

        status = 1
        ns = size(k)
        if (ns == huge(0)) return
        if (size(n) /= ns) return
        if (size(p) /= ns) return
        if (alternative_code < 0 .or. alternative_code > 2) return
        if (any(n == huge(0))) return
        allocate(statistic(ns))
        statistic = quiet_nan(0.0_dp)
        allocate(pvalue(ns))
        pvalue = quiet_nan(0.0_dp)
        allocate(native_status(ns))
        native_status = 1
        do i=1,ns
            if (n(i) < 1 .or. k(i) < 0 .or. k(i) > n(i)) cycle
            if (.not. ieee_is_finite(p(i))) cycle
            if (p(i) < 0.0_dp .or. p(i) > 1.0_dp) cycle
            r = binomtest(k(i),n(i),p(i),alternative_name(alternative_code))
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            native_status(i) = merge(1,0,ieee_is_nan(statistic(i)))
        end do
        status = 0
    end subroutine slices_binomtest

    subroutine slices_binomtest_proportion_ci( &
        k, n, alternative_code, confidence_level, method_code, &
        low, high, native_status, status)
        !! Native binomtest_proportion_ci in increasing batch-column order.
        !! @dimension n_slices = size(k)
        !! @require n_slices >= 0
        integer, intent(in) :: k(:) !! shape (n_slices); observed successes
        integer, intent(in) :: n(:) !! shape (n_slices); Bernoulli trial count; at least one
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        real(dp), intent(in) :: confidence_level !! finite confidence level in [0,1]
        integer, intent(in) :: method_code !! 0 exact; 1 Wilson; 2 continuity-corrected Wilson
        real(dp), allocatable, intent(out) :: low(:) !! shape (n_slices); lower confidence endpoint
        real(dp), allocatable, intent(out) :: high(:) !! shape (n_slices); upper confidence endpoint
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 available; 1 undefined/invalid numerical result
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch
        integer :: i, ns
        type(binomtest_result) :: r
        type(confidence_interval) :: interval

        status = 1
        ns = size(k)
        if (ns == huge(0)) return
        if (size(n) /= ns) return
        if (alternative_code < 0 .or. alternative_code > 2) return
        if (.not. ieee_is_finite(confidence_level)) return
        if (confidence_level < 0.0_dp .or. confidence_level > 1.0_dp) return
        if (method_code < 0 .or. method_code > 2) return
        if (any(n == huge(0))) return
        allocate(low(ns))
        low = quiet_nan(0.0_dp)
        allocate(high(ns))
        high = quiet_nan(0.0_dp)
        allocate(native_status(ns))
        native_status = 1
        do i=1,ns
            if (n(i) < 1 .or. k(i) < 0 .or. k(i) > n(i)) cycle
            r%k = k(i)
            r%n = n(i)
            r%alternative = alternative_name(alternative_code)
            r%statistic = quiet_nan(0.0_dp)
            r%pvalue = quiet_nan(0.0_dp)
            interval = r%proportion_ci(confidence_level,trim(binom_method(method_code)))
            low(i) = interval%low
            high(i) = interval%high
            native_status(i) = merge(1,0,ieee_is_nan(low(i)) .or. ieee_is_nan(high(i)))
        end do
        status = 0
    end subroutine slices_binomtest_proportion_ci

    subroutine slices_barnard_exact( &
        table, alternative_code, pooled, sampling_points, statistic, &
        pvalue, native_status, status)
        !! Native barnard_exact in increasing batch-column order.
        !! n_rows=n_cols=2 is required; empty batches are permitted.
        !! @dimension n_rows = size(table,1)
        !! @require n_rows >= 0
        !! @dimension n_cols = size(table,2)
        !! @require n_cols >= 0
        !! @dimension n_slices = size(table,3)
        !! @require n_slices >= 0
        integer, intent(in) :: table(:, :, :) !! shape (n_rows,n_cols,n_slices); contingency counts by batch column
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: pooled !! 0 separate Wald variances; 1 pooled variance
        integer, intent(in) :: sampling_points !! optimizer sampling control, 1 through 2**24
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test or effect statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native test p-value
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 available; 1 undefined/invalid numerical result
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch
        integer :: i, ns
        type(exact_2x2_result) :: r
        integer(int64) :: total
        integer(int64) :: c1, c2

        status = 1
        ns = size(table,3)
        if (ns == huge(0)) return
        if (size(table,1) > huge(0)/2 .or. size(table,2) > huge(0)/2) return
        if (int(size(table,1),int64)*int(size(table,2),int64) > int(huge(0),int64)) return
        if (size(table,1) /= 2 .or. size(table,2) /= 2) return
        if (alternative_code < 0 .or. alternative_code > 2) return
        if (pooled < 0 .or. pooled > 1) return
        if (sampling_points < 1 .or. sampling_points > 16777216) return
        do i=1,ns
            if (any(table(:,:,i) < 0)) cycle
            total = sum(int(table(:,:,i),int64))
            if (total > int(huge(0)/2,int64)) return
            c1 = sum(int(table(:,1,i),int64))
            c2 = sum(int(table(:,2,i),int64))
            if ((c1+1_int64)*(c2+1_int64) > int(huge(0),int64)) return
        end do
        allocate(statistic(ns))
        statistic = quiet_nan(0.0_dp)
        allocate(pvalue(ns))
        pvalue = quiet_nan(0.0_dp)
        allocate(native_status(ns))
        native_status = 1
        do i=1,ns
            if (any(table(:,:,i) < 0)) cycle
            r = barnard_exact(table(:,:,i),alternative_name(alternative_code),pooled == 1,sampling_points)
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            native_status(i) = merge(1,0,ieee_is_nan(statistic(i)))
        end do
        status = 0
    end subroutine slices_barnard_exact

    subroutine slices_boschloo_exact( &
        table, alternative_code, sampling_points, statistic, pvalue, &
        native_status, status)
        !! Native boschloo_exact in increasing batch-column order.
        !! n_rows=n_cols=2 is required; empty batches are permitted.
        !! @dimension n_rows = size(table,1)
        !! @require n_rows >= 0
        !! @dimension n_cols = size(table,2)
        !! @require n_cols >= 0
        !! @dimension n_slices = size(table,3)
        !! @require n_slices >= 0
        integer, intent(in) :: table(:, :, :) !! shape (n_rows,n_cols,n_slices); contingency counts by batch column
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: sampling_points !! optimizer sampling control, 1 through 2**24
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test or effect statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native test p-value
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 available; 1 undefined/invalid numerical result
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch
        integer :: i, ns
        type(exact_2x2_result) :: r
        integer(int64) :: total
        integer(int64) :: c1, c2

        status = 1
        ns = size(table,3)
        if (ns == huge(0)) return
        if (size(table,1) > huge(0)/2 .or. size(table,2) > huge(0)/2) return
        if (int(size(table,1),int64)*int(size(table,2),int64) > int(huge(0),int64)) return
        if (size(table,1) /= 2 .or. size(table,2) /= 2) return
        if (alternative_code < 0 .or. alternative_code > 2) return
        if (sampling_points < 1 .or. sampling_points > 16777216) return
        do i=1,ns
            if (any(table(:,:,i) < 0)) cycle
            total = sum(int(table(:,:,i),int64))
            if (total > int(huge(0)/2,int64)) return
            c1 = sum(int(table(:,1,i),int64))
            c2 = sum(int(table(:,2,i),int64))
            if ((c1+1_int64)*(c2+1_int64) > int(huge(0),int64)) return
        end do
        allocate(statistic(ns))
        statistic = quiet_nan(0.0_dp)
        allocate(pvalue(ns))
        pvalue = quiet_nan(0.0_dp)
        allocate(native_status(ns))
        native_status = 1
        do i=1,ns
            if (any(table(:,:,i) < 0)) cycle
            r = boschloo_exact(table(:,:,i),alternative_name(alternative_code),sampling_points)
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            native_status(i) = merge(1,0,ieee_is_nan(statistic(i)))
        end do
        status = 0
    end subroutine slices_boschloo_exact

    subroutine slices_odds_ratio( &
        table, kind_code, statistic, native_status, status)
        !! Native odds_ratio in increasing batch-column order.
        !! n_rows=n_cols=2 is required; empty batches are permitted.
        !! @dimension n_rows = size(table,1)
        !! @require n_rows >= 0
        !! @dimension n_cols = size(table,2)
        !! @require n_cols >= 0
        !! @dimension n_slices = size(table,3)
        !! @require n_slices >= 0
        integer, intent(in) :: table(:, :, :) !! shape (n_rows,n_cols,n_slices); contingency counts by batch column
        integer, intent(in) :: kind_code !! 0 conditional; 1 sample odds ratio
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test or effect statistic
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 available; 1 undefined/invalid numerical result
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch
        integer :: i, ns
        type(odds_ratio_result) :: r
        integer(int64) :: total

        status = 1
        ns = size(table,3)
        if (ns == huge(0)) return
        if (size(table,1) > huge(0)/2 .or. size(table,2) > huge(0)/2) return
        if (int(size(table,1),int64)*int(size(table,2),int64) > int(huge(0),int64)) return
        if (size(table,1) /= 2 .or. size(table,2) /= 2) return
        if (kind_code < 0 .or. kind_code > 1) return
        do i=1,ns
            if (any(table(:,:,i) < 0)) cycle
            total = sum(int(table(:,:,i),int64))
            if (total > int(huge(0)/2,int64)) return
        end do
        allocate(statistic(ns))
        statistic = quiet_nan(0.0_dp)
        allocate(native_status(ns))
        native_status = 1
        do i=1,ns
            if (any(table(:,:,i) < 0)) cycle
            r = odds_ratio(table(:,:,i),trim(odds_kind(kind_code)))
            statistic(i) = r%statistic
            native_status(i) = merge(1,0,ieee_is_nan(statistic(i)))
        end do
        status = 0
    end subroutine slices_odds_ratio

    subroutine slices_odds_ratio_confidence_interval( &
        table, kind_code, confidence_level, alternative_code, low, &
        high, native_status, status)
        !! Native odds_ratio_confidence_interval in increasing batch-column order.
        !! n_rows=n_cols=2 is required; empty batches are permitted.
        !! @dimension n_rows = size(table,1)
        !! @require n_rows >= 0
        !! @dimension n_cols = size(table,2)
        !! @require n_cols >= 0
        !! @dimension n_slices = size(table,3)
        !! @require n_slices >= 0
        integer, intent(in) :: table(:, :, :) !! shape (n_rows,n_cols,n_slices); contingency counts by batch column
        integer, intent(in) :: kind_code !! 0 conditional; 1 sample odds ratio
        real(dp), intent(in) :: confidence_level !! finite confidence level in [0,1]
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        real(dp), allocatable, intent(out) :: low(:) !! shape (n_slices); lower confidence endpoint
        real(dp), allocatable, intent(out) :: high(:) !! shape (n_slices); upper confidence endpoint
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 available; 1 undefined/invalid numerical result
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch
        integer :: i, ns
        type(odds_ratio_result) :: r
        type(confidence_interval) :: interval
        integer(int64) :: total

        status = 1
        ns = size(table,3)
        if (ns == huge(0)) return
        if (size(table,1) > huge(0)/2 .or. size(table,2) > huge(0)/2) return
        if (int(size(table,1),int64)*int(size(table,2),int64) > int(huge(0),int64)) return
        if (size(table,1) /= 2 .or. size(table,2) /= 2) return
        if (alternative_code < 0 .or. alternative_code > 2) return
        if (kind_code < 0 .or. kind_code > 1) return
        if (.not. ieee_is_finite(confidence_level)) return
        if (confidence_level < 0.0_dp .or. confidence_level > 1.0_dp) return
        do i=1,ns
            if (any(table(:,:,i) < 0)) cycle
            total = sum(int(table(:,:,i),int64))
            if (total > int(huge(0)/2,int64)) return
        end do
        allocate(low(ns))
        low = quiet_nan(0.0_dp)
        allocate(high(ns))
        high = quiet_nan(0.0_dp)
        allocate(native_status(ns))
        native_status = 1
        do i=1,ns
            if (any(table(:,:,i) < 0)) cycle
            r%table = table(:,:,i)
            r%kind = odds_kind(kind_code)
            r%statistic = quiet_nan(0.0_dp)
            interval = r%confidence_interval(confidence_level,alternative_name(alternative_code))
            low(i) = interval%low
            high(i) = interval%high
            native_status(i) = merge(1,0,ieee_is_nan(low(i)) .or. ieee_is_nan(high(i)))
        end do
        status = 0
    end subroutine slices_odds_ratio_confidence_interval

    subroutine slices_relative_risk( &
        exposed_cases, exposed_total, control_cases, control_total, relative_risk, &
        native_status, status)
        !! Native relative_risk in increasing batch-column order.
        !! @dimension n_slices = size(exposed_cases)
        !! @require n_slices >= 0
        integer, intent(in) :: exposed_cases(:) !! shape (n_slices); cases in the exposed group
        integer, intent(in) :: exposed_total(:) !! shape (n_slices); exposed group size; at least one
        integer, intent(in) :: control_cases(:) !! shape (n_slices); cases in the control group
        integer, intent(in) :: control_total(:) !! shape (n_slices); control group size; at least one
        real(dp), allocatable, intent(out) :: relative_risk(:) !! shape (n_slices); exposed risk divided by control risk
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 available; 1 undefined/invalid numerical result
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch
        integer :: i, ns
        type(relative_risk_result) :: r

        status = 1
        ns = size(exposed_cases)
        if (ns == huge(0)) return
        if (size(exposed_total) /= ns) return
        if (size(control_cases) /= ns) return
        if (size(control_total) /= ns) return
        allocate(relative_risk(ns))
        relative_risk = quiet_nan(0.0_dp)
        allocate(native_status(ns))
        native_status = 1
        do i=1,ns
            if (exposed_total(i) < 1 .or. control_total(i) < 1) cycle
            if (exposed_cases(i) < 0 .or. control_cases(i) < 0) cycle
            if (exposed_cases(i) > exposed_total(i) .or. control_cases(i) > control_total(i)) cycle
            r = native_relative_risk(exposed_cases(i),exposed_total(i),control_cases(i),control_total(i))
            relative_risk(i) = r%relative_risk
            native_status(i) = merge(1,0,ieee_is_nan(relative_risk(i)))
        end do
        status = 0
    end subroutine slices_relative_risk

    subroutine slices_relative_risk_confidence_interval( &
        exposed_cases, exposed_total, control_cases, control_total, confidence_level, &
        low, high, native_status, status)
        !! Native relative_risk_confidence_interval in increasing batch-column order.
        !! @dimension n_slices = size(exposed_cases)
        !! @require n_slices >= 0
        integer, intent(in) :: exposed_cases(:) !! shape (n_slices); cases in the exposed group
        integer, intent(in) :: exposed_total(:) !! shape (n_slices); exposed group size; at least one
        integer, intent(in) :: control_cases(:) !! shape (n_slices); cases in the control group
        integer, intent(in) :: control_total(:) !! shape (n_slices); control group size; at least one
        real(dp), intent(in) :: confidence_level !! finite confidence level in [0,1]
        real(dp), allocatable, intent(out) :: low(:) !! shape (n_slices); lower confidence endpoint
        real(dp), allocatable, intent(out) :: high(:) !! shape (n_slices); upper confidence endpoint
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 available; 1 undefined/invalid numerical result
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch
        integer :: i, ns
        type(relative_risk_result) :: r
        type(confidence_interval) :: interval

        status = 1
        ns = size(exposed_cases)
        if (ns == huge(0)) return
        if (size(exposed_total) /= ns) return
        if (size(control_cases) /= ns) return
        if (size(control_total) /= ns) return
        if (.not. ieee_is_finite(confidence_level)) return
        if (confidence_level < 0.0_dp .or. confidence_level > 1.0_dp) return
        allocate(low(ns))
        low = quiet_nan(0.0_dp)
        allocate(high(ns))
        high = quiet_nan(0.0_dp)
        allocate(native_status(ns))
        native_status = 1
        do i=1,ns
            if (exposed_total(i) < 1 .or. control_total(i) < 1) cycle
            if (exposed_cases(i) < 0 .or. control_cases(i) < 0) cycle
            if (exposed_cases(i) > exposed_total(i) .or. control_cases(i) > control_total(i)) cycle
            r = native_relative_risk(exposed_cases(i),exposed_total(i),control_cases(i),control_total(i))
            interval = r%confidence_interval(confidence_level)
            low(i) = interval%low
            high(i) = interval%high
            native_status(i) = merge(1,0,ieee_is_nan(low(i)) .or. ieee_is_nan(high(i)))
        end do
        status = 0
    end subroutine slices_relative_risk_confidence_interval

    subroutine slices_association( &
        table, method_code, correction, lambda_, statistic, &
        native_status, status)
        !! Native association in increasing batch-column order.
        !! @dimension n_rows = size(table,1)
        !! @require n_rows >= 0
        !! @dimension n_cols = size(table,2)
        !! @require n_cols >= 0
        !! @dimension n_slices = size(table,3)
        !! @require n_slices >= 0
        integer, intent(in) :: table(:, :, :) !! shape (n_rows,n_cols,n_slices); contingency counts by batch column
        integer, intent(in) :: method_code !! 0 Cramer; 1 Tschuprow; 2 Pearson
        integer, intent(in) :: correction !! 0 no Yates correction; 1 apply correction
        real(dp), intent(in) :: lambda_ !! finite Cressie-Read power parameter
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test or effect statistic
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 available; 1 undefined/invalid numerical result
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch
        integer :: i, ns
        integer(int64) :: total

        status = 1
        ns = size(table,3)
        if (ns == huge(0)) return
        if (size(table,1) > huge(0)/2 .or. size(table,2) > huge(0)/2) return
        if (int(size(table,1),int64)*int(size(table,2),int64) > int(huge(0),int64)) return
        if (method_code < 0 .or. method_code > 2) return
        if (correction < 0 .or. correction > 1) return
        if (.not. ieee_is_finite(lambda_)) return
        do i=1,ns
            if (any(table(:,:,i) < 0)) cycle
            total = sum(int(table(:,:,i),int64))
            if (total > int(huge(0)/2,int64)) return
        end do
        allocate(statistic(ns))
        statistic = quiet_nan(0.0_dp)
        allocate(native_status(ns))
        native_status = 1
        do i=1,ns
            if (any(table(:,:,i) < 0)) cycle
            statistic(i) = association(table(:,:,i),trim(association_method(method_code)), &
                correction == 1,lambda_)
            native_status(i) = merge(1,0,ieee_is_nan(statistic(i)))
        end do
        status = 0
    end subroutine slices_association

    subroutine slices_margins_real( &
        values, row_sums, column_sums, status)
        !! Native margins_real in increasing batch-column order.
        !! @dimension n_rows = size(values,1)
        !! @require n_rows >= 0
        !! @dimension n_cols = size(values,2)
        !! @require n_cols >= 0
        !! @dimension n_slices = size(values,3)
        !! @require n_slices >= 0
        real(dp), intent(in) :: values(:, :, :) !! shape (n_rows,n_cols,n_slices); real matrices by batch column
        real(dp), allocatable, intent(out) :: row_sums(:, :) !! shape (n_rows,n_slices); row totals in native margin0 order
        real(dp), allocatable, intent(out) :: column_sums(:, :) !! shape (n_cols,n_slices); column totals in native margin1 order
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch
        integer :: i, ns
        real(dp), allocatable :: m0(:, :), m1(:, :)
        integer :: j

        status = 1
        ns = size(values,3)
        if (ns == huge(0)) return
        if (size(values,1) > huge(0)/2 .or. size(values,2) > huge(0)/2) return
        if (int(size(values,1),int64)*int(size(values,2),int64) > int(huge(0),int64)) return
        allocate(row_sums(size(values,1),ns))
        row_sums = quiet_nan(0.0_dp)
        allocate(column_sums(size(values,2),ns))
        column_sums = quiet_nan(0.0_dp)
        do i=1,ns
            call margins(values(:,:,i),m0,m1)
            row_sums(:,i) = m0(:,1)
            column_sums(:,i) = m1(1,:)
        end do
        status = 0
    end subroutine slices_margins_real

    subroutine slices_margins_integer( &
        table, row_sums, column_sums, status)
        !! Native margins_integer in increasing batch-column order.
        !! @dimension n_rows = size(table,1)
        !! @require n_rows >= 0
        !! @dimension n_cols = size(table,2)
        !! @require n_cols >= 0
        !! @dimension n_slices = size(table,3)
        !! @require n_slices >= 0
        integer, intent(in) :: table(:, :, :) !! shape (n_rows,n_cols,n_slices); contingency counts by batch column
        integer, allocatable, intent(out) :: row_sums(:, :) !! shape (n_rows,n_slices); row totals in native margin0 order
        integer, allocatable, intent(out) :: column_sums(:, :) !! shape (n_cols,n_slices); column totals in native margin1 order
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch
        integer :: i, ns
        integer, allocatable :: m0(:, :), m1(:, :)
        integer :: j
        integer(int64) :: total

        status = 1
        ns = size(table,3)
        if (ns == huge(0)) return
        if (size(table,1) > huge(0)/2 .or. size(table,2) > huge(0)/2) return
        if (int(size(table,1),int64)*int(size(table,2),int64) > int(huge(0),int64)) return
        do i=1,ns
            do j=1,size(table,1)
                total = sum(int(table(j,:,i),int64))
                if (total > int(huge(0),int64) .or. total < -int(huge(0),int64)-1_int64) return
            end do
            do j=1,size(table,2)
                total = sum(int(table(:,j,i),int64))
                if (total > int(huge(0),int64) .or. total < -int(huge(0),int64)-1_int64) return
            end do
        end do
        allocate(row_sums(size(table,1),ns))
        row_sums = 0
        allocate(column_sums(size(table,2),ns))
        column_sums = 0
        do i=1,ns
            call margins(table(:,:,i),m0,m1)
            row_sums(:,i) = m0(:,1)
            column_sums(:,i) = m1(1,:)
        end do
        status = 0
    end subroutine slices_margins_integer

    subroutine slices_combine_pvalues( &
        ps, weights, has_weights, method_code, nan_policy, &
        statistic, pvalue, native_status, status)
        !! Native combine_pvalues in increasing batch-column order.
        !! @dimension n_obs = size(ps,1)
        !! @require n_obs >= 0
        !! @dimension n_slices = size(ps,2)
        !! @require n_slices >= 0
        real(dp), intent(in) :: ps(:, :) !! shape (n_obs,n_slices); p-values by observation column
        real(dp), intent(in) :: weights(:, :) !! shape (n_obs,n_slices); Stouffer weights; ignored unless selected
        integer, intent(in) :: has_weights !! 0 unit weights; 1 use supplied Stouffer weights
        integer, intent(in) :: method_code !! 0 Fisher; 1 Pearson; 2 Mudholkar-George; 3 Tippett; 4 Stouffer
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test or effect statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native test p-value
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 available; 1 undefined/invalid numerical result
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch
        integer :: i, ns
        type(combined_pvalue_result) :: r
        real(dp), allocatable :: sample(:), w(:), result(:)
        logical, allocatable :: keep(:)

        status = 1
        ns = size(ps,2)
        if (ns == huge(0)) return
        if (size(ps,1) > huge(0)/2) return
        if (nan_policy < 0 .or. nan_policy > 2) return
        if (method_code < 0 .or. method_code > 4) return
        if (size(weights,1) /= size(ps,1) .or. size(weights,2) /= ns) return
        if (has_weights < 0 .or. has_weights > 1) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(ps))) return
            if (method_code == 4 .and. has_weights == 1) then
                if (any(ieee_is_nan(weights))) return
            end if
        end if
        allocate(statistic(ns))
        statistic = quiet_nan(0.0_dp)
        allocate(pvalue(ns))
        pvalue = quiet_nan(0.0_dp)
        allocate(native_status(ns))
        native_status = 1
        do i=1,ns
            sample = ps(:,i)
            keep = .not. ieee_is_nan(sample)
            w = weights(:,i)
            if (method_code == 4 .and. has_weights == 1) keep = keep .and. .not. ieee_is_nan(w)
            if (nan_policy == 1) then
                sample = pack(sample,keep)
                w = pack(w,keep)
            end if
            if (method_code == 4 .and. has_weights == 1) then
                if (any(.not. ieee_is_finite(w))) cycle
                r = combine_pvalues(sample,trim(combine_method(method_code)),w)
            else
                r = combine_pvalues(sample,trim(combine_method(method_code)))
            end if
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            native_status(i) = merge(1,0,ieee_is_nan(statistic(i)))
        end do
        status = 0
    end subroutine slices_combine_pvalues

    subroutine slices_false_discovery_control( &
        ps, method_code, nan_policy, adjusted, native_status, &
        status)
        !! Native false_discovery_control in increasing batch-column order.
        !! @dimension n_obs = size(ps,1)
        !! @require n_obs >= 0
        !! @dimension n_slices = size(ps,2)
        !! @require n_slices >= 0
        real(dp), intent(in) :: ps(:, :) !! shape (n_obs,n_slices); p-values by observation column
        integer, intent(in) :: method_code !! 0 Benjamini-Hochberg; 1 Benjamini-Yekutieli
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject NaNs
        real(dp), allocatable, intent(out) :: adjusted(:, :) !! shape (n_obs,n_slices); adjusted p-values; omitted positions NaN
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 available; 1 undefined/invalid numerical result
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch
        integer :: i, ns
        real(dp), allocatable :: sample(:), w(:), result(:)
        logical, allocatable :: keep(:)

        status = 1
        ns = size(ps,2)
        if (ns == huge(0)) return
        if (size(ps,1) > huge(0)/2) return
        if (nan_policy < 0 .or. nan_policy > 2) return
        if (method_code < 0 .or. method_code > 1) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(ps))) return
        end if
        allocate(adjusted(size(ps,1),ns))
        adjusted = quiet_nan(0.0_dp)
        allocate(native_status(ns))
        native_status = 1
        do i=1,ns
            sample = ps(:,i)
            keep = .not. ieee_is_nan(sample)
            if (nan_policy == 1) then
                sample = pack(sample,keep)
            end if
            result = false_discovery_control(sample,fdr_method(method_code))
            if (size(result) /= size(sample)) then
                status = 3
                return
            end if
            if (nan_policy == 1) then
                call scatter_adjusted(result,keep,adjusted(:,i))
            else
                adjusted(:,i) = result
            end if
            native_status(i) = merge(1,0,any(ieee_is_nan(result)))
        end do
        status = 0
    end subroutine slices_false_discovery_control

    subroutine scatter_adjusted(values,keep,output)
        !! n=size(keep)=size(output)>=0; size(values)=count(keep).
        real(dp), intent(in) :: values(:) !! shape (k); adjusted retained p-values; k=count(keep)
        logical, intent(in) :: keep(:) !! shape (n); retained positions
        real(dp), intent(out) :: output(:) !! shape (n); original positions; omitted values are NaN
        integer :: j, k
        output = quiet_nan(0.0_dp)
        k = 0
        do j=1,size(keep)
            if (.not. keep(j)) cycle
            k = k+1
            output(j) = values(k)
        end do
    end subroutine scatter_adjusted

    pure function alternative_name(code) result(name)
        integer, intent(in) :: code !! validated method enumeration
        character(len=9) :: name
        name = "two-sided"
        if (code == 1) name = "less"
        if (code == 2) name = "greater"
    end function alternative_name

    pure function binom_method(code) result(name)
        integer, intent(in) :: code !! validated method enumeration
        character(len=8) :: name
        name = "exact"
        if (code == 1) name = "wilson"
        if (code == 2) name = "wilsoncc"
    end function binom_method

    pure function odds_kind(code) result(name)
        integer, intent(in) :: code !! validated method enumeration
        character(len=11) :: name
        name = "conditional"
        if (code == 1) name = "sample"
    end function odds_kind

    pure function association_method(code) result(name)
        integer, intent(in) :: code !! validated method enumeration
        character(len=9) :: name
        name = "cramer"
        if (code == 1) name = "tschuprow"
        if (code == 2) name = "pearson"
    end function association_method

    pure function combine_method(code) result(name)
        integer, intent(in) :: code !! validated method enumeration
        character(len=18) :: name
        name = "fisher"
        if (code == 1) name = "pearson"
        if (code == 2) name = "mudholkar_george"
        if (code == 3) name = "tippett"
        if (code == 4) name = "stouffer"
    end function combine_method

    pure function fdr_method(code) result(name)
        integer, intent(in) :: code !! validated method enumeration
        character(len=2) :: name
        name = "bh"
        if (code == 1) name = "by"
    end function fdr_method
end module scifort_contingency_bridge
