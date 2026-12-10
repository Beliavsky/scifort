! SPDX-License-Identifier: MIT
module scifort_hypothesis_extended_bridge
    use, intrinsic :: iso_fortran_env, only : int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_hypothesis_extended, only : ranksums, wilcoxon, chisquare, power_divergence, &
        fisher_exact, chi2_contingency, ranksums_result, wilcoxon_result, power_divergence_result, &
        fisher_exact_result, chi2_contingency_result
    implicit none
    private
    public :: slices_ranksums, slices_wilcoxon, slices_chisquare, slices_power_divergence
    public :: slices_fisher_exact, slices_chi2_contingency
contains

    subroutine slices_ranksums(x,y,alternative_code,nan_policy,statistic,pvalue,status)
        !! @dimension n_x = size(x,1)
        !! @dimension n_y = size(y,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_x >= 0
        !! @require n_y >= 0
        !! @require n_slices >= 0
        !! Independent lengths; the native integer variance product must fit.
        real(dp), intent(in) :: x(:, :) !! shape (n_x,n_slices); first observation columns
        real(dp), intent(in) :: y(:, :) !! shape (n_y,n_slices); second observation columns
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit independently; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); normal rank-sum statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); alternative p-value
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        type(ranksums_result) :: r
        real(dp), allocatable :: a(:), b(:)
        integer :: i, nx, ny, n

        status = 1
        if (.not. options_valid(alternative_code,nan_policy)) return
        if (size(y,2) /= size(x,2)) return
        nx = size(x,1)
        ny = size(y,1)
        if (nx > huge(0)/2-ny) return
        n = nx+ny+1
        if (nx > 0 .and. ny > 0) then
            if (nx > huge(0)/n/ny) return
        end if
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x)) .or. any(ieee_is_nan(y))) return
        end if
        allocate(statistic(size(x,2)),pvalue(size(x,2)))
        do i=1,size(x,2)
            a = x(:,i)
            b = y(:,i)
            if (nan_policy == 1) then
                a = pack(x(:,i),.not. ieee_is_nan(x(:,i)))
                b = pack(y(:,i),.not. ieee_is_nan(y(:,i)))
            end if
            r = ranksums(a,b,alternative_name(alternative_code))
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
        end do
        status = 0
    end subroutine slices_ranksums

    subroutine slices_wilcoxon(x,y,has_y,zero_code,correction,alternative_code,method_code, &
            nan_policy,statistic,pvalue,zstatistic,status)
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        !! n_obs<=1023 protects native null-variance products with 32-bit default integers.
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); differences or first paired samples
        real(dp), intent(in) :: y(:, :) !! shape (n_obs,n_slices); second samples; ignored when has_y=0
        integer, intent(in) :: has_y !! 0 differences; 1 paired inputs
        integer, intent(in) :: zero_code !! 0 wilcox; 1 pratt; 2 zsplit
        integer, intent(in) :: correction !! 0 disabled; 1 enabled for asymptotic method
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: method_code !! 0 auto; 1 exact; 2 asymptotic; 3 exhaustive permutation
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit paired NaNs; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native signed-rank statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native method p-value
        real(dp), allocatable, intent(out) :: zstatistic(:) !! shape (n_slices); z statistic; NaN outside asymptotic mode
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        type(wilcoxon_result) :: r
        real(dp), allocatable :: a(:), b(:)
        logical, allocatable :: keep(:)
        integer :: i
        character(len=6) :: zero_name
        character(len=11) :: method_name

        status = 1
        if (.not. options_valid(alternative_code,nan_policy)) return
        if (any(shape(y) /= shape(x))) return
        if (has_y < 0 .or. has_y > 1 .or. correction < 0 .or. correction > 1) return
        if (zero_code < 0 .or. zero_code > 2 .or. method_code < 0 .or. method_code > 3) return
        if (size(x,1) > 1023) return
        zero_name = 'wilcox'
        if (zero_code == 1) zero_name = 'pratt'
        if (zero_code == 2) zero_name = 'zsplit'
        method_name = 'auto'
        if (method_code == 1) method_name = 'exact'
        if (method_code == 2) method_name = 'asymptotic'
        if (method_code == 3) method_name = 'permutation'
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x))) return
            if (has_y == 1) then
                if (any(ieee_is_nan(y))) return
            end if
        end if
        allocate(statistic(size(x,2)),pvalue(size(x,2)),zstatistic(size(x,2)))
        do i=1,size(x,2)
            a = x(:,i)
            b = y(:,i)
            if (nan_policy == 1) then
                keep = .not. ieee_is_nan(a)
                if (has_y == 1) keep = keep .and. .not. ieee_is_nan(b)
                a = pack(x(:,i),keep)
                b = pack(y(:,i),keep)
            end if
            if (has_y == 1) then
                r = wilcoxon(a,b,zero_name,correction == 1,alternative_name(alternative_code),method_name)
            else
                r = wilcoxon(a,zero_method=zero_name,correction=correction == 1, &
                    alternative=alternative_name(alternative_code),method=method_name)
            end if
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            zstatistic(i) = r%zstatistic
        end do
        status = 0
    end subroutine slices_wilcoxon

    subroutine slices_chisquare(f_obs,f_exp,has_exp,ddof,nan_policy,statistic,pvalue,status)
        !! @dimension n_categories = size(f_obs,1)
        !! @dimension n_slices = size(f_obs,2)
        !! @require n_categories >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: f_obs(:, :) !! shape (n_categories,n_slices); observed frequencies
        real(dp), intent(in) :: f_exp(:, :) !! shape (n_categories,n_slices); expected frequencies; inactive when absent
        integer, intent(in) :: has_exp !! 0 uniform expectation; 1 supplied expectation
        integer, intent(in) :: ddof !! signed degrees-of-freedom adjustment
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit paired frequencies; 2 reject active NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); Pearson chi-square statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native chi-square p-value
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        call frequency_tests(f_obs,f_exp,has_exp,ddof,1.0_dp,nan_policy,statistic,pvalue,status)
    end subroutine slices_chisquare

    subroutine slices_power_divergence(f_obs,f_exp,has_exp,ddof,lambda_,nan_policy,statistic,pvalue,status)
        !! @dimension n_categories = size(f_obs,1)
        !! @dimension n_slices = size(f_obs,2)
        !! @require n_categories >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: f_obs(:, :) !! shape (n_categories,n_slices); observed frequencies
        real(dp), intent(in) :: f_exp(:, :) !! shape (n_categories,n_slices); expected frequencies; inactive when absent
        integer, intent(in) :: has_exp !! 0 uniform expectation; 1 supplied expectation
        integer, intent(in) :: ddof !! signed degrees-of-freedom adjustment
        real(dp), intent(in) :: lambda_ !! finite Cressie-Read power
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit paired frequencies; 2 reject active NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); power-divergence statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native chi-square p-value
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        call frequency_tests(f_obs,f_exp,has_exp,ddof,lambda_,nan_policy,statistic,pvalue,status)
    end subroutine slices_power_divergence

    subroutine frequency_tests(f_obs,f_exp,has_exp,ddof,lambda_,nan_policy,statistic,pvalue,status)
        !! n=size(f_obs,1), m=size(f_obs,2); zero extents allowed.
        !! Both arrays have identical shapes; inactive expectations are ignored.
        real(dp), intent(in) :: f_obs(:, :) !! shape (n,m); observed frequencies
        real(dp), intent(in) :: f_exp(:, :) !! shape (n,m); optional expected frequencies
        integer, intent(in) :: has_exp !! 0 uniform; 1 supplied expectation
        integer, intent(in) :: ddof !! signed degrees-of-freedom adjustment
        real(dp), intent(in) :: lambda_ !! finite Cressie-Read power
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit pairs; 2 reject active NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (m); native statistics
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (m); native p-values
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        type(power_divergence_result) :: r
        real(dp), allocatable :: a(:), b(:)
        logical, allocatable :: keep(:)
        integer(int64) :: df
        integer :: i

        status = 1
        if (.not. options_valid(0,nan_policy)) return
        if (has_exp < 0 .or. has_exp > 1 .or. .not. ieee_is_finite(lambda_)) return
        if (any(shape(f_exp) /= shape(f_obs))) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(f_obs))) return
            if (has_exp == 1) then
                if (any(ieee_is_nan(f_exp))) return
            end if
        end if
        allocate(statistic(size(f_obs,2)),pvalue(size(f_obs,2)))
        do i=1,size(f_obs,2)
            a = f_obs(:,i)
            b = f_exp(:,i)
            if (nan_policy == 1) then
                keep = .not. ieee_is_nan(a)
                if (has_exp == 1) keep = keep .and. .not. ieee_is_nan(b)
                a = pack(f_obs(:,i),keep)
                b = pack(f_exp(:,i),keep)
            end if
            df = int(size(a),int64)-1_int64-int(ddof,int64)
            status = 1
            if (df > int(huge(0),int64) .or. df < -int(huge(0),int64)-1_int64) return
            if (has_exp == 1) then
                r = power_divergence(a,b,ddof,lambda_)
            else
                r = power_divergence(a,ddof=ddof,lambda_=lambda_)
            end if
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
        end do
        status = 0
    end subroutine frequency_tests

    subroutine slices_fisher_exact(table,alternative_code,statistic,pvalue,status)
        !! @dimension n_rows = size(table,1)
        !! @dimension n_cols = size(table,2)
        !! @dimension n_tables = size(table,3)
        !! @require n_rows >= 1
        !! @require n_cols >= 1
        !! @require n_tables >= 0
        !! n_rows=n_cols=2; nonnegative tables require twice their total to fit a default integer.
        integer, intent(in) :: table(:, :, :) !! shape (n_rows,n_cols,n_tables); integer tables, each 2 by 2
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_tables); sample odds ratios
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_tables); exact hypergeometric p-values
        integer, intent(out) :: status !! 0 success; 1 invalid shape/option/count sum
        type(fisher_exact_result) :: r
        integer :: i

        status = 1
        if (.not. options_valid(alternative_code,0)) return
        if (size(table,1) /= 2 .or. size(table,2) /= 2) return
        do i=1,size(table,3)
            if (any(table(:,:,i) < 0)) cycle
            if (sum(int(table(:,:,i),int64)) > int(huge(0)/2,int64)) return
        end do
        allocate(statistic(size(table,3)),pvalue(size(table,3)))
        do i=1,size(table,3)
            r = fisher_exact(table(:,:,i),alternative_name(alternative_code))
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
        end do
        status = 0
    end subroutine slices_fisher_exact

    subroutine slices_chi2_contingency(observed,correction,lambda_,statistic,pvalue,dof,expected_freq,status)
        !! @dimension n_rows = size(observed,1)
        !! @dimension n_cols = size(observed,2)
        !! @dimension n_tables = size(observed,3)
        !! @require n_rows >= 1
        !! @require n_cols >= 1
        !! @require n_tables >= 0
        !! Per-table element count must fit a default integer; zero batch size is allowed.
        real(dp), intent(in) :: observed(:, :, :) !! shape (n_rows,n_cols,n_tables); observed two-dimensional tables
        integer, intent(in) :: correction !! 0 disabled; 1 Yates correction when dof=1
        real(dp), intent(in) :: lambda_ !! finite Cressie-Read power
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_tables); native test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_tables); native chi-square p-value
        integer, allocatable, intent(out) :: dof(:) !! shape (n_tables); degrees of freedom
        real(dp), allocatable, intent(out) :: expected_freq(:, :, :) !! shape (n_rows,n_cols,n_tables); expectations
        integer, intent(out) :: status !! 0 success; 1 invalid shape/option; 3 native expected shape mismatch
        type(chi2_contingency_result) :: r
        integer :: i

        status = 1
        if (size(observed,1) < 1 .or. size(observed,2) < 1) return
        if (int(size(observed,1),int64)*int(size(observed,2),int64) > int(huge(0),int64)) return
        if (correction < 0 .or. correction > 1 .or. .not. ieee_is_finite(lambda_)) return
        allocate(statistic(size(observed,3)),pvalue(size(observed,3)),dof(size(observed,3)))
        allocate(expected_freq(size(observed,1),size(observed,2),size(observed,3)))
        do i=1,size(observed,3)
            r = chi2_contingency(observed(:,:,i),correction == 1,lambda_)
            status = 3
            if (.not. allocated(r%expected_freq)) return
            if (any(shape(r%expected_freq) /= shape(observed(:,:,i)))) return
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            dof(i) = r%dof
            expected_freq(:,:,i) = r%expected_freq
        end do
        status = 0
    end subroutine slices_chi2_contingency

    pure logical function options_valid(alternative_code,nan_policy) result(valid)
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject NaNs
        valid = alternative_code >= 0 .and. alternative_code <= 2 .and. &
            nan_policy >= 0 .and. nan_policy <= 2
    end function options_valid

    pure function alternative_name(code) result(name)
        integer, intent(in) :: code !! validated alternative code
        character(len=9) :: name
        name = 'two-sided'
        if (code == 1) name = 'less'
        if (code == 2) name = 'greater'
    end function alternative_name
end module scifort_hypothesis_extended_bridge
