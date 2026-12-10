! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_hypothesis_cdf_bridge
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_goodness_of_fit, only : ks_1samp, kstest, cramervonmises, &
        kstest_result, significance_result
    implicit none
    private
    public :: callbacks_ks_1samp, callbacks_kstest, callbacks_cramervonmises
    abstract interface
        function scalar_cdf(x) result(value)
            import dp
            implicit none
            real(dp), intent(in) :: x !! point at which to evaluate the reference CDF
            real(dp) :: value
        end function
    end interface
contains
    recursive subroutine callbacks_ks_1samp(x,cdf_func,alternative_code,method_code, &
            nan_policy,statistic,pvalue,statistic_location,statistic_sign,status)
        !! Evaluate native ks_1samp against a caller CDF, visiting columns in order.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        procedure(scalar_cdf) :: cdf_func !! scalar reference CDF; called only for native-valid samples
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: method_code !! 0 auto; 1 exact; 2 approx; 3 asymp
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit NaNs; 2 reject observed NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test statistics
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native p-values
        real(dp), allocatable, intent(out) :: statistic_location(:) !! shape (n_slices); KS extremum points
        integer, allocatable, intent(out) :: statistic_sign(:) !! shape (n_slices); +1 D+; -1 D-; 0 invalid
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 observed NaN rejection
        call cdf_columns(x,cdf_func,1,alternative_code,method_code,nan_policy, &
            statistic,pvalue,statistic_location,statistic_sign,status)
    end subroutine

    recursive subroutine callbacks_kstest(x,cdf_func,alternative_code,method_code, &
            nan_policy,statistic,pvalue,statistic_location,statistic_sign,status)
        !! Evaluate native kstest against a caller CDF, visiting columns in order.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        procedure(scalar_cdf) :: cdf_func !! scalar reference CDF; called only for native-valid samples
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: method_code !! 0 auto; 1 exact; 2 approx; 3 asymp
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit NaNs; 2 reject observed NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test statistics
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native p-values
        real(dp), allocatable, intent(out) :: statistic_location(:) !! shape (n_slices); KS extremum points
        integer, allocatable, intent(out) :: statistic_sign(:) !! shape (n_slices); +1 D+; -1 D-; 0 invalid
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 observed NaN rejection
        call cdf_columns(x,cdf_func,3,alternative_code,method_code,nan_policy, &
            statistic,pvalue,statistic_location,statistic_sign,status)
    end subroutine

    recursive subroutine callbacks_cramervonmises(x,cdf_func, &
            nan_policy,statistic,pvalue,status)
        !! Evaluate native cramervonmises against a caller CDF, visiting columns in order.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        procedure(scalar_cdf) :: cdf_func !! scalar reference CDF; called only for native-valid samples
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit NaNs; 2 reject observed NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test statistics
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native p-values
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 observed NaN rejection
        real(dp), allocatable :: statistic_location(:)
        integer, allocatable :: statistic_sign(:)
        call cdf_columns(x,cdf_func,2,0,0,nan_policy, &
            statistic,pvalue,statistic_location,statistic_sign,status)
    end subroutine

    recursive subroutine cdf_columns(x,cdf_func,test,alternative_code,method_code,nan_policy, &
            statistic,pvalue,location,sign,status)
        !! nr=size(x,1)>=0; ns=size(x,2)>=0. Output vectors have one entry per column.
        !! NaN omission precedes native size/finite checks; native routines select callback points.
        real(dp), intent(in) :: x(:, :) !! shape (nr,ns); observation columns
        procedure(scalar_cdf) :: cdf_func !! caller scalar reference CDF
        integer, intent(in) :: test !! 1 KS; 2 Cramer-von Mises; 3 native one-sample KS generic
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: method_code !! 0 auto; 1 exact; 2 approx; 3 asymp
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject observed NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (ns); native statistics
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (ns); native p-values
        real(dp), allocatable, intent(out) :: location(:) !! shape (ns); KS extrema; NaN for CVM/invalid
        integer, allocatable, intent(out) :: sign(:) !! shape (ns); KS signs; zero for CVM/invalid
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 observed NaN rejection
        type(kstest_result) :: k
        type(significance_result) :: c
        real(dp), allocatable :: sample(:)
        integer :: i
        status = 1
        if (test < 1 .or. test > 3) return
        if (alternative_code < 0 .or. alternative_code > 2) return
        if (method_code < 0 .or. method_code > 3) return
        if (nan_policy < 0 .or. nan_policy > 2 .or. size(x,1) > huge(0)/2) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x))) return
        end if
        allocate(statistic(size(x,2)),pvalue(size(x,2)),location(size(x,2)),sign(size(x,2)))
        location = quiet_nan(0.0_dp)
        sign = 0
        do i=1,size(x,2)
            sample = x(:,i)
            if (nan_policy == 1) sample = pack(x(:,i),.not. ieee_is_nan(x(:,i)))
            if (test == 2) then
                c = cramervonmises(sample,cdf_func)
                statistic(i) = c%statistic
                pvalue(i) = c%pvalue
            else
                if (test == 1) then
                    k = ks_1samp(sample,cdf_func,alternative_name(alternative_code), &
                                trim(method_name(method_code)))
                else
                    ! Name the procedure argument to disambiguate the two native generic forms.
                    k = kstest(sample,cdf=cdf_func,alternative=alternative_name(alternative_code), &
                               method=trim(method_name(method_code)))
                end if
                statistic(i) = k%statistic
                pvalue(i) = k%pvalue
                location(i) = k%statistic_location
                sign(i) = k%statistic_sign
            end if
        end do
        status = 0
    end subroutine

    pure function alternative_name(code) result(name)
        integer, intent(in) :: code !! validated alternative enumeration
        character(len=9) :: name
        name = 'two-sided'
        if (code == 1) name = 'less'
        if (code == 2) name = 'greater'
    end function alternative_name

    pure function method_name(code) result(name)
        integer, intent(in) :: code !! validated p-value-method enumeration
        character(len=10) :: name
        name = 'auto'
        if (code == 1) name = 'exact'
        if (code == 2) name = 'approx'
        if (code == 3) name = 'asymp'
    end function method_name

end module
