! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_multiple_comparisons_bridge
    use, intrinsic :: iso_fortran_env, only : int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_poisson, only : poisson_ppf
    use scifort_hypothesis_extended, only : sample_group
    use scifort_multiple_comparisons, only : alexandergovern, alexandergovern_result, &
        tukey_hsd, tukey_hsd_result, dunnett, dunnett_result, poisson_means_test, &
        poisson_means_test_result, matrix_confidence_interval, vector_confidence_interval
    implicit none
    private
    public :: slices_alexandergovern, slices_tukey_hsd, slices_tukey_hsd_confidence_interval
    public :: slices_dunnett, slices_dunnett_confidence_interval, slices_poisson_means_test
contains

    subroutine slices_alexandergovern( &
        values, lengths, nan_policy, statistic, pvalue, native_status, status)
        !! Native alexandergovern with staged caller-owned results.
        !! @dimension n_values = size(values,1)
        !! @require n_values >= 0
        !! @dimension n_groups = size(lengths)
        !! @require n_groups >= 1
        !! @dimension n_slices = size(values,2)
        !! @require n_slices >= 0
        real(dp), intent(in) :: values(:, :) !! shape (n_values,n_slices); packed independent samples
        integer, intent(in) :: lengths(:) !! shape (n_groups); nonnegative group lengths summing to n_values
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit within each group; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native test p-value
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 available; 1 undefined/invalid numerical result
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch
        integer :: ns, ng, i
        type(sample_group), allocatable :: groups(:)
        type(alexandergovern_result) :: r
        status = 1
        ns = size(values,2)
        ng = size(lengths)
        if (.not. valid_layout(values,lengths,nan_policy)) return
        if (nan_policy == 2 .and. any(ieee_is_nan(values))) then
            status = 2
            return
        end if
        if (ng < 2) return
        allocate(statistic(ns),pvalue(ns),native_status(ns))
        statistic = quiet_nan(0.0_dp)
        pvalue = quiet_nan(0.0_dp)
        native_status = 1
        do i=1,ns
            call load_groups(values(:,i),lengths,nan_policy,groups)
            r = alexandergovern(groups)
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            native_status(i) = merge(1,0,ieee_is_nan(r%statistic) .or. ieee_is_nan(r%pvalue))
        end do
        status = 0
    end subroutine slices_alexandergovern

    subroutine slices_tukey_hsd( &
        values, lengths, equal_var, nan_policy, statistic, pvalue, df, stand_err, &
        native_status, status)
        !! Native tukey_hsd with staged caller-owned results.
        !! @dimension n_values = size(values,1)
        !! @require n_values >= 0
        !! @dimension n_groups = size(lengths)
        !! @require n_groups >= 1
        !! @dimension n_slices = size(values,2)
        !! @require n_slices >= 0
        real(dp), intent(in) :: values(:, :) !! shape (n_values,n_slices); packed independent samples
        integer, intent(in) :: lengths(:) !! shape (n_groups); nonnegative group lengths summing to n_values
        integer, intent(in) :: equal_var !! 0 Games-Howell; 1 Tukey/Tukey-Kramer
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit within each group; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:, :, :) !! shape (n_groups,n_groups,n_slices); native test statistic
        real(dp), allocatable, intent(out) :: pvalue(:, :, :) !! shape (n_groups,n_groups,n_slices); native test p-value
        real(dp), allocatable, intent(out) :: df(:, :, :) !! shape (n_groups,n_groups,n_slices); pairwise reference degrees of freed
        !! om
        real(dp), allocatable, intent(out) :: stand_err(:, :, :) !! shape (n_groups,n_groups,n_slices); studentized-range standard e
        !! rrors
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 available; 1 undefined/invalid numerical result
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch
        integer :: ns, ng, i
        type(sample_group), allocatable :: groups(:)
        type(tukey_hsd_result) :: r
        status = 1
        ns = size(values,2)
        ng = size(lengths)
        if (.not. valid_layout(values,lengths,nan_policy)) return
        if (nan_policy == 2 .and. any(ieee_is_nan(values))) then
            status = 2
            return
        end if
        if (ng < 2 .or. equal_var < 0 .or. equal_var > 1) return
        if (.not. safe_matrix(ng,ns)) return
        allocate(statistic(ng,ng,ns),pvalue(ng,ng,ns),df(ng,ng,ns),stand_err(ng,ng,ns),native_status(ns))
        statistic = quiet_nan(0.0_dp)
        pvalue = quiet_nan(0.0_dp)
        df = quiet_nan(0.0_dp)
        stand_err = quiet_nan(0.0_dp)
        native_status = 1
        do i=1,ns
            call load_groups(values(:,i),lengths,nan_policy,groups)
            r = tukey_hsd(groups,equal_var == 1)
            if (.not. allocated(r%statistic) .or. .not. allocated(r%pvalue) .or. &
                    .not. allocated(r%df) .or. .not. allocated(r%stand_err)) then
                status = 3
                return
            end if
            if (any(shape(r%statistic) /= [ng,ng]) .or. any(shape(r%pvalue) /= [ng,ng]) .or. &
                    any(shape(r%df) /= [ng,ng]) .or. any(shape(r%stand_err) /= [ng,ng])) then
                status = 3
                return
            end if
            statistic(:,:,i) = r%statistic
            pvalue(:,:,i) = r%pvalue
            df(:,:,i) = r%df
            stand_err(:,:,i) = r%stand_err
            native_status(i) = merge(1,0,any(ieee_is_nan(r%statistic)) .or. any(ieee_is_nan(r%pvalue)))
        end do
        status = 0
    end subroutine slices_tukey_hsd

    subroutine slices_tukey_hsd_confidence_interval( &
        statistic, df, stand_err, confidence_level, low, high, native_status, status)
        !! Native tukey_hsd_confidence_interval with staged caller-owned results.
        !! @dimension n_groups = size(statistic,1)
        !! @require n_groups >= 0
        !! @dimension n_slices = size(statistic,3)
        !! @require n_slices >= 0
        real(dp), intent(in) :: statistic(:, :, :) !! shape (n_groups,n_groups,n_slices); native test statistic
        real(dp), intent(in) :: df(:, :, :) !! shape (n_groups,n_groups,n_slices); pairwise reference degrees of freedom
        real(dp), intent(in) :: stand_err(:, :, :) !! shape (n_groups,n_groups,n_slices); studentized-range standard errors
        real(dp), intent(in) :: confidence_level !! finite simultaneous confidence level strictly between zero and one
        real(dp), allocatable, intent(out) :: low(:, :, :) !! shape (n_groups,n_groups,n_slices); lower simultaneous confidence limi
        !! ts
        real(dp), allocatable, intent(out) :: high(:, :, :) !! shape (n_groups,n_groups,n_slices); upper simultaneous confidence lim
        !! its
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 available; 1 undefined/invalid numerical result
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch
        integer :: ng, ns, i
        type(tukey_hsd_result) :: r
        type(matrix_confidence_interval) :: ci
        status = 1
        ng = size(statistic,1)
        ns = size(statistic,3)
        if (.not. safe_matrix(ng,ns)) return
        if (size(statistic,2) /= ng) return
        if (any(shape(df) /= shape(statistic)) .or. any(shape(stand_err) /= shape(statistic))) return
        if (.not. valid_level(confidence_level)) return
        allocate(low(ng,ng,ns),high(ng,ng,ns),native_status(ns))
        low = quiet_nan(0.0_dp)
        high = quiet_nan(0.0_dp)
        native_status = 1
        do i=1,ns
            if (ng < 2) cycle
            r%ntreatments = ng
            r%statistic = statistic(:,:,i)
            r%df = df(:,:,i)
            r%stand_err = stand_err(:,:,i)
            ci = r%confidence_interval(confidence_level)
            if (.not. allocated(ci%low) .or. .not. allocated(ci%high)) then
                status = 3
                return
            end if
            if (any(shape(ci%low) /= [ng,ng]) .or. any(shape(ci%high) /= [ng,ng])) then
                status = 3
                return
            end if
            low(:,:,i) = ci%low
            high(:,:,i) = ci%high
            native_status(i) = merge(1,0,any(ieee_is_nan(ci%low)) .or. any(ieee_is_nan(ci%high)))
        end do
        status = 0
    end subroutine slices_tukey_hsd_confidence_interval

    subroutine slices_dunnett( &
        values, lengths, control, alternative_code, maxpts, nan_policy, statistic, pvalue, &
        rho, mean_samples, n_samples, residual_df, n_control_used, pooled_std, mean_control, &
        native_status, status)
        !! Native dunnett with staged caller-owned results.
        !! @dimension n_values = size(values,1)
        !! @require n_values >= 0
        !! @dimension n_groups = size(lengths)
        !! @require n_groups >= 1
        !! @dimension n_slices = size(values,2)
        !! @require n_slices >= 0
        !! @dimension n_control = size(control,1)
        !! @require n_control >= 0
        real(dp), intent(in) :: values(:, :) !! shape (n_values,n_slices); packed independent samples
        integer, intent(in) :: lengths(:) !! shape (n_groups); nonnegative group lengths summing to n_values
        real(dp), intent(in) :: control(:, :) !! shape (n_control,n_slices); control samples by batch column
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: maxpts !! positive multivariate-t integration point budget
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit within each group; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:, :) !! shape (n_groups,n_slices); native test statistic
        real(dp), allocatable, intent(out) :: pvalue(:, :) !! shape (n_groups,n_slices); native test p-value
        real(dp), allocatable, intent(out) :: rho(:, :, :) !! shape (n_groups,n_groups,n_slices); comparison correlation matrices
        real(dp), allocatable, intent(out) :: mean_samples(:, :) !! shape (n_groups,n_slices); treatment sample means
        integer, allocatable, intent(out) :: n_samples(:, :) !! shape (n_groups,n_slices); retained treatment sample sizes
        integer, allocatable, intent(out) :: residual_df(:) !! shape (n_slices); pooled residual degrees of freedom
        integer, allocatable, intent(out) :: n_control_used(:) !! shape (n_slices); retained control sample sizes
        real(dp), allocatable, intent(out) :: pooled_std(:) !! shape (n_slices); pooled residual standard deviation
        real(dp), allocatable, intent(out) :: mean_control(:) !! shape (n_slices); control sample means
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 available; 1 undefined/invalid numerical result
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch
        integer :: ns, ng, i
        type(sample_group), allocatable :: groups(:)
        type(dunnett_result) :: r
        real(dp), allocatable :: c(:)
        status = 1
        ns = size(values,2)
        ng = size(lengths)
        if (.not. valid_layout(values,lengths,nan_policy)) return
        if (nan_policy == 2 .and. any(ieee_is_nan(values))) then
            status = 2
            return
        end if
        if (.not. safe_matrix(ng,ns) .or. ng > huge(0)/5000) return
        if (size(control,2) /= ns .or. size(control,1) >= huge(0)/2-size(values,1)) return
        if (int(size(control,1),int64)*int(ns,int64) > int(huge(0),int64)) return
        if (alternative_code < 0 .or. alternative_code > 2 .or. maxpts < 1) return
        if (nan_policy == 2 .and. any(ieee_is_nan(control))) then
            status = 2
            return
        end if
        allocate(statistic(ng,ns),pvalue(ng,ns),rho(ng,ng,ns),mean_samples(ng,ns),n_samples(ng,ns), &
            residual_df(ns),n_control_used(ns),pooled_std(ns),mean_control(ns),native_status(ns))
        do i=1,ns
            call load_groups(values(:,i),lengths,nan_policy,groups)
            if (nan_policy == 1) then
                c = pack(control(:,i),.not. ieee_is_nan(control(:,i)))
            else
                c = control(:,i)
            end if
            r = dunnett(groups,c,alternative_name(alternative_code),maxpts)
            if (.not. allocated(r%statistic) .or. .not. allocated(r%pvalue) .or. &
                    .not. allocated(r%rho) .or. .not. allocated(r%mean_samples) .or. &
                    .not. allocated(r%n_samples)) then
                status = 3
                return
            end if
            if (size(r%statistic) /= ng .or. size(r%pvalue) /= ng .or. &
                    any(shape(r%rho) /= [ng,ng]) .or. size(r%mean_samples) /= ng .or. size(r%n_samples) /= ng) then
                status = 3
                return
            end if
            statistic(:,i) = r%statistic
            pvalue(:,i) = r%pvalue
            rho(:,:,i) = r%rho
            mean_samples(:,i) = r%mean_samples
            n_samples(:,i) = r%n_samples
            residual_df(i) = r%df
            n_control_used(i) = r%n_control
            pooled_std(i) = r%std
            mean_control(i) = r%mean_control
            native_status(i) = merge(1,0,any(ieee_is_nan(r%statistic)) .or. any(ieee_is_nan(r%pvalue)))
        end do
        status = 0
    end subroutine slices_dunnett

    subroutine slices_dunnett_confidence_interval( &
        statistic, rho, mean_samples, n_samples, residual_df, n_control_used, pooled_std, &
        mean_control, alternative_code, confidence_level, maxpts, low, high, native_status, &
        status)
        !! Native dunnett_confidence_interval with staged caller-owned results.
        !! @dimension n_groups = size(statistic,1)
        !! @require n_groups >= 0
        !! @dimension n_slices = size(statistic,2)
        !! @require n_slices >= 0
        real(dp), intent(in) :: statistic(:, :) !! shape (n_groups,n_slices); native test statistic
        real(dp), intent(in) :: rho(:, :, :) !! shape (n_groups,n_groups,n_slices); comparison correlation matrices
        real(dp), intent(in) :: mean_samples(:, :) !! shape (n_groups,n_slices); treatment sample means
        integer, intent(in) :: n_samples(:, :) !! shape (n_groups,n_slices); retained treatment sample sizes
        integer, intent(in) :: residual_df(:) !! shape (n_slices); pooled residual degrees of freedom
        integer, intent(in) :: n_control_used(:) !! shape (n_slices); retained control sample sizes
        real(dp), intent(in) :: pooled_std(:) !! shape (n_slices); pooled residual standard deviation
        real(dp), intent(in) :: mean_control(:) !! shape (n_slices); control sample means
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        real(dp), intent(in) :: confidence_level !! finite simultaneous confidence level strictly between zero and one
        integer, intent(in) :: maxpts !! positive multivariate-t integration point budget
        real(dp), allocatable, intent(out) :: low(:, :) !! shape (n_groups,n_slices); lower simultaneous confidence limits
        real(dp), allocatable, intent(out) :: high(:, :) !! shape (n_groups,n_slices); upper simultaneous confidence limits
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 available; 1 undefined/invalid numerical result
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch
        integer :: ng, ns, i
        type(dunnett_result) :: r
        type(vector_confidence_interval) :: ci
        status = 1
        ng = size(statistic,1)
        ns = size(statistic,2)
        if (.not. safe_matrix(ng,ns) .or. ng > huge(0)/5000) return
        if (any(shape(rho) /= [ng,ng,ns]) .or. any(shape(mean_samples) /= [ng,ns]) .or. &
                any(shape(n_samples) /= [ng,ns])) return
        if (size(residual_df) /= ns .or. size(n_control_used) /= ns .or. &
                size(pooled_std) /= ns .or. size(mean_control) /= ns) return
        if (alternative_code < 0 .or. alternative_code > 2 .or. maxpts < 1) return
        if (.not. valid_level(confidence_level)) return
        allocate(low(ng,ns),high(ng,ns),native_status(ns))
        low = quiet_nan(0.0_dp)
        high = quiet_nan(0.0_dp)
        native_status = 1
        do i=1,ns
            if (ng < 1 .or. residual_df(i) < 1 .or. n_control_used(i) < 1) cycle
            if (any(n_samples(:,i) < 1)) cycle
            if (.not. ieee_is_finite(pooled_std(i)) .or. pooled_std(i) <= 0.0_dp) cycle
            if (.not. ieee_is_finite(mean_control(i)) .or. any(.not. ieee_is_finite(mean_samples(:,i)))) cycle
            if (any(.not. ieee_is_finite(rho(:,:,i)))) cycle
            r%statistic = statistic(:,i)
            r%rho = rho(:,:,i)
            r%mean_samples = mean_samples(:,i)
            r%n_samples = n_samples(:,i)
            r%df = residual_df(i)
            r%n_control = n_control_used(i)
            r%std = pooled_std(i)
            r%mean_control = mean_control(i)
            r%alternative = alternative_name(alternative_code)
            ci = r%confidence_interval(confidence_level,maxpts)
            if (.not. allocated(ci%low) .or. .not. allocated(ci%high)) then
                status = 3
                return
            end if
            if (size(ci%low) /= ng .or. size(ci%high) /= ng) then
                status = 3
                return
            end if
            low(:,i) = ci%low
            high(:,i) = ci%high
            native_status(i) = merge(1,0,any(ieee_is_nan(ci%low)) .or. any(ieee_is_nan(ci%high)))
        end do
        status = 0
    end subroutine slices_dunnett_confidence_interval

    subroutine slices_poisson_means_test( &
        k1, n1, k2, n2, diff, alternative_code, statistic, pvalue, native_status, status)
        !! Native poisson_means_test with staged caller-owned results.
        !! @dimension n_slices = size(k1)
        !! @require n_slices >= 0
        integer, intent(in) :: k1(:) !! shape (n_slices); first observed counts; nonnegative
        real(dp), intent(in) :: n1(:) !! shape (n_slices); first exposures; finite and positive
        integer, intent(in) :: k2(:) !! shape (n_slices); second observed counts; nonnegative
        real(dp), intent(in) :: n2(:) !! shape (n_slices); second exposures; finite and positive
        real(dp), intent(in) :: diff(:) !! shape (n_slices); null mean differences; finite and nonnegative
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native test p-value
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); 0 available; 1 undefined/invalid numerical result
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 staged mismatch
        integer :: ns, i
        real(dp) :: rate, mu1, mu2, upper
        type(poisson_means_test_result) :: r
        status = 1
        ns = size(k1)
        if (ns == huge(0)) return
        if (size(n1) /= ns .or. size(k2) /= ns .or. size(n2) /= ns .or. size(diff) /= ns) return
        if (alternative_code < 0 .or. alternative_code > 2) return
        do i=1,ns
            if (k1(i) < 0 .or. k2(i) < 0) cycle
            if (int(k1(i),int64)+int(k2(i),int64) >= int(huge(0),int64)) return
            if (.not. valid_poisson(n1(i),n2(i),diff(i))) cycle
            rate = (real(k1(i)+k2(i),dp)-diff(i)*n1(i))/(n1(i)+n2(i))
            if (rate <= 0.0_dp) cycle
            mu1 = n1(i)*(rate+diff(i))
            mu2 = n2(i)*rate
            if (.not. ieee_is_finite(mu1) .or. .not. ieee_is_finite(mu2)) return
            upper = poisson_ppf(1.0_dp-1.0e-16_dp,mu1)
            if (.not. ieee_is_finite(upper)) return
            if (upper >= real(huge(0),dp)) return
            upper = poisson_ppf(1.0_dp-1.0e-16_dp,mu2)
            if (.not. ieee_is_finite(upper)) return
            if (upper >= real(huge(0),dp)) return
        end do
        allocate(statistic(ns),pvalue(ns),native_status(ns))
        statistic = quiet_nan(0.0_dp)
        pvalue = quiet_nan(0.0_dp)
        native_status = 1
        do i=1,ns
            if (k1(i) < 0 .or. k2(i) < 0) cycle
            if (.not. valid_poisson(n1(i),n2(i),diff(i))) cycle
            r = poisson_means_test(k1(i),n1(i),k2(i),n2(i),diff(i),alternative_name(alternative_code))
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            native_status(i) = merge(1,0,ieee_is_nan(r%statistic) .or. ieee_is_nan(r%pvalue))
        end do
        status = 0
    end subroutine slices_poisson_means_test

    logical function valid_layout(values,lengths,nan_policy) result(ok)
        !! nv=size(values,1)>=0, ns=size(values,2)>=0, ng=size(lengths)>=1.
        !! Nonnegative lengths must sum to nv, with nv<huge(default integer)/2.
        real(dp), intent(in) :: values(:, :) !! shape (nv,ns); packed observations
        integer, intent(in) :: lengths(:) !! shape (ng); independent group lengths
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject
        ok = .false.
        if (size(lengths) < 1 .or. nan_policy < 0 .or. nan_policy > 2) return
        if (any(lengths < 0)) return
        if (sum(int(lengths,int64)) /= int(size(values,1),int64)) return
        if (size(values,1) >= huge(0)/2) return
        if (int(size(values,1),int64)*int(size(values,2),int64) > int(huge(0),int64)) return
        if (size(lengths) == huge(0) .or. size(values,2) == huge(0)) return
        ok = .true.
    end function valid_layout

    subroutine load_groups(values,lengths,nan_policy,groups)
        !! ng=size(lengths)>=1; nv=size(values)=sum(lengths), all lengths nonnegative.
        real(dp), intent(in) :: values(:) !! shape (nv); concatenated observations
        integer, intent(in) :: lengths(:) !! shape (ng); group lengths
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject already preflighted
        type(sample_group), allocatable, intent(out) :: groups(:) !! shape (ng); native samples
        integer :: j, first, last
        allocate(groups(size(lengths)))
        first = 1
        do j=1,size(lengths)
            last = first+lengths(j)-1
            if (nan_policy == 1) then
                groups(j)%values = pack(values(first:last),.not. ieee_is_nan(values(first:last)))
            else
                groups(j)%values = values(first:last)
            end if
            first = last+1
        end do
    end subroutine load_groups

    logical function safe_matrix(ng,ns) result(ok)
        integer, intent(in) :: ng !! matrix/group dimension, nonnegative
        integer, intent(in) :: ns !! independent batch count, nonnegative
        integer(int64) :: cells
        ok = .false.
        if (ng < 0 .or. ns < 0 .or. ns == huge(0)) return
        cells = int(ng,int64)*int(ng,int64)
        if (cells > int(huge(0),int64)) return
        ! Divide before multiplication to protect the guard itself.
        if (ns > 0) then
            if (cells > int(huge(0),int64)/int(ns,int64)) return
        end if
        ok = .true.
    end function safe_matrix

    logical function valid_level(level) result(ok)
        real(dp), intent(in) :: level !! simultaneous confidence level
        ok = ieee_is_finite(level) .and. level > 0.0_dp .and. level < 1.0_dp
    end function valid_level

    logical function valid_poisson(n1,n2,diff) result(ok)
        real(dp), intent(in) :: n1 !! first exposure
        real(dp), intent(in) :: n2 !! second exposure
        real(dp), intent(in) :: diff !! null rate difference
        ok = ieee_is_finite(n1) .and. ieee_is_finite(n2) .and. ieee_is_finite(diff)
        ok = ok .and. n1 > 0.0_dp .and. n2 > 0.0_dp .and. diff >= 0.0_dp
    end function valid_poisson

    function alternative_name(code) result(name)
        integer, intent(in) :: code !! 0 two-sided; 1 less; 2 greater
        character(len=9) :: name
        name = 'two-sided'
        if (code == 1) name = 'less'
        if (code == 2) name = 'greater'
    end function alternative_name
end module scifort_multiple_comparisons_bridge
