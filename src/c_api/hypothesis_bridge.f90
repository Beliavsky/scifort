! SPDX-License-Identifier: MIT
module scifort_hypothesis_bridge
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_hypothesis, only : ttest_1samp, ttest_ind, ttest_ind_from_stats, ttest_rel, &
        pearsonr, spearmanr, mannwhitneyu, ttest_result, correlation_test_result, mannwhitneyu_result
    implicit none
    private
    public :: slices_ttest_1samp, slices_ttest_ind, slices_ttest_ind_from_stats
    public :: slices_ttest_rel, slices_pearsonr, slices_spearmanr, slices_mannwhitneyu
contains

    pure subroutine slices_ttest_1samp( &
        x, popmean, alternative_code, nan_policy, statistic, pvalue, df, status)
        !! Observation columns are independent tests; zero extents are permitted.
        !! @dimension n_obs = size(x,1)
        !! @require n_obs >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); first observation columns
        real(dp), intent(in) :: popmean(:) !! shape (n_slices); null population means
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject observation NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native alternative p-value
        real(dp), allocatable, intent(out) :: df(:) !! shape (n_slices); native degrees of freedom
        integer, intent(out) :: status !! 0 success; 1 invalid call option/shape; 2 NaN rejected
        type(ttest_result) :: result_value
        real(dp), allocatable :: selected(:)
        integer :: i

        status = 1
        if (.not. valid_options(alternative_code,nan_policy)) return
        if (size(popmean) /= size(x,2)) return
        status = 2
        if (nan_policy == 2 .and. any(ieee_is_nan(x))) return
        allocate(statistic(size(x,2)),pvalue(size(x,2)),df(size(x,2)))
        do i=1,size(x,2)
            selected = x(:,i)
            if (nan_policy == 1) selected = pack(x(:,i),.not. ieee_is_nan(x(:,i)))
            result_value = ttest_1samp(selected,popmean(i),alternative_name(alternative_code))
            statistic(i) = result_value%statistic
            pvalue(i) = result_value%pvalue
            df(i) = result_value%df
        end do
        status = 0
    end subroutine slices_ttest_1samp

    pure subroutine slices_ttest_ind( &
        x, y, alternative_code, equal_var, nan_policy, statistic, pvalue, df, status)
        !! Observation columns are independent tests; zero extents are permitted.
        !! @dimension n_x = size(x,1)
        !! @require n_x >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        !! @dimension n_y = size(y,1)
        !! @require n_y >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_x,n_slices); first observation columns
        real(dp), intent(in) :: y(:, :) !! shape (n_y,n_slices); second observation columns
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: equal_var !! 0 Welch; 1 pooled variance
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject observation NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native alternative p-value
        real(dp), allocatable, intent(out) :: df(:) !! shape (n_slices); native degrees of freedom
        integer, intent(out) :: status !! 0 success; 1 invalid call option/shape; 2 NaN rejected

        call two_samples(x,y,1,equal_var,alternative_code,nan_policy, &
            statistic,pvalue,df,status)
    end subroutine slices_ttest_ind

    pure subroutine slices_ttest_ind_from_stats( &
        mean1, std1, nobs1, mean2, std2, nobs2, alternative_code, equal_var, statistic, pvalue, df, status)
        !! @dimension n_slices = size(mean1)
        !! @require n_slices >= 0
        real(dp), intent(in) :: mean1(:) !! shape (n_slices); first sample means
        real(dp), intent(in) :: std1(:) !! shape (n_slices); first corrected standard deviations
        integer, intent(in) :: nobs1(:) !! shape (n_slices); first observation counts; native invalid counts produce NaN
        real(dp), intent(in) :: mean2(:) !! shape (n_slices); second sample means
        real(dp), intent(in) :: std2(:) !! shape (n_slices); second corrected standard deviations
        integer, intent(in) :: nobs2(:) !! shape (n_slices); second observation counts; native invalid counts produce NaN
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: equal_var !! 0 Welch; 1 pooled variance
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native alternative p-value
        real(dp), allocatable, intent(out) :: df(:) !! shape (n_slices); native degrees of freedom
        integer, intent(out) :: status !! 0 success; 1 invalid call option/shape; 2 NaN rejected
        type(ttest_result) :: result_value
        integer :: i, n

        status = 1
        n = size(mean1)
        if (any([size(std1),size(nobs1),size(mean2),size(std2),size(nobs2)] /= n)) return
        if (.not. valid_options(alternative_code,0)) return
        if (equal_var < 0 .or. equal_var > 1) return
        do i=1,n
            if (nobs1(i) > 0 .and. nobs2(i) > 0) then
                if (nobs1(i) > huge(0)-nobs2(i)) return
            end if
        end do
        allocate(statistic(n),pvalue(n),df(n))
        do i=1,n
            result_value = ttest_ind_from_stats(mean1(i),std1(i),nobs1(i),mean2(i),std2(i),nobs2(i), &
                equal_var == 1,alternative_name(alternative_code))
            statistic(i) = result_value%statistic
            pvalue(i) = result_value%pvalue
            df(i) = result_value%df
        end do
        status = 0
    end subroutine slices_ttest_ind_from_stats

    pure subroutine slices_ttest_rel( &
        x, y, alternative_code, nan_policy, statistic, pvalue, df, status)
        !! Observation columns are independent tests; zero extents are permitted.
        !! @dimension n_obs = size(x,1)
        !! @require n_obs >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); first observation columns
        real(dp), intent(in) :: y(:, :) !! shape (n_obs,n_slices); second observation columns
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject observation NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native alternative p-value
        real(dp), allocatable, intent(out) :: df(:) !! shape (n_slices); native degrees of freedom
        integer, intent(out) :: status !! 0 success; 1 invalid call option/shape; 2 NaN rejected

        call two_samples(x,y,2,0,alternative_code,nan_policy, &
            statistic,pvalue,df,status)
    end subroutine slices_ttest_rel

    pure subroutine slices_pearsonr( &
        x, y, alternative_code, nan_policy, statistic, pvalue, status)
        !! Observation columns are independent tests; zero extents are permitted.
        !! @dimension n_obs = size(x,1)
        !! @require n_obs >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); first observation columns
        real(dp), intent(in) :: y(:, :) !! shape (n_obs,n_slices); second observation columns
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject observation NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native alternative p-value
        integer, intent(out) :: status !! 0 success; 1 invalid call option/shape; 2 NaN rejected
        real(dp), allocatable :: unused_df(:)

        call two_samples(x,y,3,0,alternative_code,nan_policy, &
            statistic,pvalue,unused_df,status)
    end subroutine slices_pearsonr

    pure subroutine slices_spearmanr( &
        x, y, alternative_code, nan_policy, statistic, pvalue, status)
        !! Observation columns are independent tests; zero extents are permitted.
        !! @dimension n_obs = size(x,1)
        !! @require n_obs >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); first observation columns
        real(dp), intent(in) :: y(:, :) !! shape (n_obs,n_slices); second observation columns
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject observation NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native alternative p-value
        integer, intent(out) :: status !! 0 success; 1 invalid call option/shape; 2 NaN rejected
        real(dp), allocatable :: unused_df(:)

        call two_samples(x,y,4,0,alternative_code,nan_policy, &
            statistic,pvalue,unused_df,status)
    end subroutine slices_spearmanr

    pure subroutine slices_mannwhitneyu( &
        x, y, alternative_code, use_continuity, nan_policy, statistic, pvalue, status)
        !! Observation columns are independent tests; zero extents are permitted.
        !! @dimension n_x = size(x,1)
        !! @require n_x >= 0
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        !! @dimension n_y = size(y,1)
        !! @require n_y >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_x,n_slices); first observation columns
        real(dp), intent(in) :: y(:, :) !! shape (n_y,n_slices); second observation columns
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: use_continuity !! 0 no correction; 1 continuity correction
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject observation NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native alternative p-value
        integer, intent(out) :: status !! 0 success; 1 invalid call option/shape; 2 NaN rejected
        real(dp), allocatable :: unused_df(:)

        call two_samples(x,y,5,use_continuity,alternative_code,nan_policy, &
            statistic,pvalue,unused_df,status)
    end subroutine slices_mannwhitneyu

    pure subroutine two_samples(x,y,operation,flag,alternative_code,nan_policy, &
            statistic,pvalue,df,status)
        !! nx=size(x,1), ny=size(y,1), m=size(x,2); zero extents are allowed.
        !! Paired operations 2..4 require nx=ny; both inputs have m columns.
        !! Independent operations require nx+ny < huge(default integer).
        !! Rank methods also require twice the ranked length to fit a default integer.
        real(dp), intent(in) :: x(:, :) !! shape (nx,m); first observation columns
        real(dp), intent(in) :: y(:, :) !! shape (ny,m); second observation columns
        integer, intent(in) :: operation !! 1 independent t; 2 paired t; 3 Pearson; 4 Spearman; 5 U
        integer, intent(in) :: flag !! pooled-variance or continuity flag, 0 or 1
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject observation NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (m); native test statistics
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (m); native p-values
        real(dp), allocatable, intent(out) :: df(:) !! shape (m); t degrees of freedom; zero for correlations/U
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 NaN rejected
        type(ttest_result) :: t_result
        type(correlation_test_result) :: c_result
        type(mannwhitneyu_result) :: u_result
        real(dp), allocatable :: a(:), b(:)
        logical, allocatable :: mask(:)
        integer :: i, m
        character(len=9) :: alternative

        status = 1
        if (.not. valid_options(alternative_code,nan_policy)) return
        if (operation < 1 .or. operation > 5 .or. flag < 0 .or. flag > 1) return
        m = size(x,2)
        if (size(y,2) /= m) return
        if (operation >= 2 .and. operation <= 4) then
            if (size(x,1) /= size(y,1)) return
        else
            if (size(x,1) >= huge(0)-size(y,1)) return
        end if
        ! Average ranks add two indices in the existing native ranking engine.
        if (operation == 4) then
            if (size(x,1) > huge(0)/2) return
        else if (operation == 5) then
            if (size(x,1) > huge(0)/2-size(y,1)) return
        end if
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x)) .or. any(ieee_is_nan(y))) return
        end if
        alternative = alternative_name(alternative_code)
        allocate(statistic(m),pvalue(m),df(m))
        df = 0.0_dp
        do i=1,m
            a = x(:,i)
            b = y(:,i)
            if (nan_policy == 1) then
                if (operation >= 2 .and. operation <= 4) then
                    mask = .not. (ieee_is_nan(a) .or. ieee_is_nan(b))
                    a = pack(x(:,i),mask)
                    b = pack(y(:,i),mask)
                else
                    a = pack(x(:,i),.not. ieee_is_nan(x(:,i)))
                    b = pack(y(:,i),.not. ieee_is_nan(y(:,i)))
                end if
            end if
            select case (operation)
            case (1)
                t_result = ttest_ind(a,b,flag == 1,alternative)
            case (2)
                t_result = ttest_rel(a,b,alternative)
            case (3)
                c_result = pearsonr(a,b,alternative)
            case (4)
                c_result = spearmanr(a,b,alternative)
            case (5)
                u_result = mannwhitneyu(a,b,alternative,flag == 1)
            end select
            if (operation <= 2) then
                statistic(i) = t_result%statistic
                pvalue(i) = t_result%pvalue
                df(i) = t_result%df
            else if (operation <= 4) then
                statistic(i) = c_result%statistic
                pvalue(i) = c_result%pvalue
            else
                statistic(i) = u_result%statistic
                pvalue(i) = u_result%pvalue
            end if
        end do
        status = 0
    end subroutine two_samples

    pure logical function valid_options(alternative_code,nan_policy) result(valid)
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject observation NaNs
        valid = alternative_code >= 0 .and. alternative_code <= 2 .and. &
            nan_policy >= 0 .and. nan_policy <= 2
    end function valid_options

    pure function alternative_name(code) result(name)
        integer, intent(in) :: code !! validated alternative code, 0..2
        character(len=9) :: name
        name = 'two-sided'
        if (code == 1) name = 'less'
        if (code == 2) name = 'greater'
    end function alternative_name
end module scifort_hypothesis_bridge
