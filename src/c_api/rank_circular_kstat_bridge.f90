! SPDX-License-Identifier: MIT
module scifort_rank_circular_kstat_bridge
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_constants, only : scifort_pi
    use scifort_math, only : quiet_nan
    use scifort_descriptive_rank_engine, only : rankdata_vector_core, tiecorrect
    use scifort_descriptive_circular_engine, only : circular_vector, &
        circular_kind_mean, circular_kind_var, circular_kind_std
    use scifort_descriptive_kstat_engine, only : kstat_vector, kstatvar_vector
    implicit none
    private
    public :: slices_rankdata, slices_tiecorrect, slices_circmean, slices_circvar
    public :: slices_circstd, slices_kstat, slices_kstatvar
contains

    pure subroutine slices_rankdata(x, method_code, nan_policy, value, status)
        !! Evaluate rankdata independently for each observation column.
        !! n_obs=size(x,1), n_slices=size(x,2); both may be zero.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observations by column
        integer, intent(in) :: method_code !! 1 average; 2 min; 3 max; 4 dense; 5 ordinal
        integer, intent(in) :: nan_policy !! 0 native; 1 omit NaNs; 2 reject input NaNs
        real(dp), allocatable, intent(out) :: value(:, :) !! shape (n_obs,n_slices); ranks
        integer, intent(out) :: status !! 0 valid; 1 invalid option; 2 NaN; 3 result mismatch
        integer :: i
        character(len=9) :: policy
        character(len=7), parameter :: methods(5) = &
            [character(len=7) :: "average","min","max","dense","ordinal"]
        real(dp), allocatable :: column(:)

        status = 1
        if (method_code < 1 .or. method_code > 5) return
        call prepare_columns(x,nan_policy,policy,status)
        if (status /= 0) return
        allocate(value(size(x,1),size(x,2)))
        do i=1,size(x,2)
            column = rankdata_vector_core(x(:,i),methods(method_code),policy)
            if (size(column) /= size(x,1)) then
                status = 3
                return
            end if
            value(:,i) = column
        end do
    end subroutine slices_rankdata

    pure subroutine slices_tiecorrect(x, nan_policy, value, status)
        !! Evaluate tiecorrect independently for each observation column.
        !! n_obs=size(x,1), n_slices=size(x,2); both may be zero.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observations by column
        integer, intent(in) :: nan_policy !! 0 native; 1 omit NaNs; 2 reject input NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); native statistic by column
        integer, intent(out) :: status !! 0 valid; 1 invalid option; 2 NaN; 3 result mismatch
        integer :: i
        character(len=9) :: policy

        status = 1
        call prepare_columns(x,nan_policy,policy,status)
        if (status /= 0) return
        allocate(value(size(x,2)))
        do i=1,size(x,2)
            if (nan_policy == 1) then
                value(i) = tiecorrect(pack(x(:,i),.not. ieee_is_nan(x(:,i))))
            else
                value(i) = tiecorrect(x(:,i))
            end if
        end do
    end subroutine slices_tiecorrect

    pure subroutine slices_circmean(x, high, low, nan_policy, value, status)
        !! Evaluate circmean independently for each observation column.
        !! n_obs=size(x,1), n_slices=size(x,2); both may be zero.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observations by column
        real(dp), intent(in) :: high !! finite upper boundary of a full angle, greater than low
        real(dp), intent(in) :: low !! finite lower boundary of a full angle
        integer, intent(in) :: nan_policy !! 0 native; 1 omit NaNs; 2 reject input NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); native statistic by column
        integer, intent(out) :: status !! 0 valid; 1 invalid option; 2 NaN; 3 result mismatch

        call circular_slices(x,circular_kind_mean,high,low,0, &
            nan_policy,value,status)
    end subroutine slices_circmean

    pure subroutine slices_circvar(x, high, low, nan_policy, value, status)
        !! Evaluate circvar independently for each observation column.
        !! n_obs=size(x,1), n_slices=size(x,2); both may be zero.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observations by column
        real(dp), intent(in) :: high !! finite upper boundary of a full angle, greater than low
        real(dp), intent(in) :: low !! finite lower boundary of a full angle
        integer, intent(in) :: nan_policy !! 0 native; 1 omit NaNs; 2 reject input NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); native statistic by column
        integer, intent(out) :: status !! 0 valid; 1 invalid option; 2 NaN; 3 result mismatch

        call circular_slices(x,circular_kind_var,high,low,0, &
            nan_policy,value,status)
    end subroutine slices_circvar

    pure subroutine slices_circstd(x, high, low, normalize, nan_policy, value, status)
        !! Evaluate circstd independently for each observation column.
        !! n_obs=size(x,1), n_slices=size(x,2); both may be zero.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observations by column
        real(dp), intent(in) :: high !! finite upper boundary of a full angle, greater than low
        real(dp), intent(in) :: low !! finite lower boundary of a full angle
        integer, intent(in) :: normalize !! 0 angle-unit standard deviation; 1 dimensionless
        integer, intent(in) :: nan_policy !! 0 native; 1 omit NaNs; 2 reject input NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); native statistic by column
        integer, intent(out) :: status !! 0 valid; 1 invalid option; 2 NaN; 3 result mismatch

        call circular_slices(x,circular_kind_std,high,low,normalize, &
            nan_policy,value,status)
    end subroutine slices_circstd

    pure subroutine slices_kstat(x, order, nan_policy, value, status)
        !! Evaluate kstat independently for each observation column.
        !! n_obs=size(x,1), n_slices=size(x,2); both may be zero.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observations by column
        integer, intent(in) :: order !! kstat order 1..4; kstatvar order 1..2
        integer, intent(in) :: nan_policy !! 0 native; 1 omit NaNs; 2 reject input NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); native statistic by column
        integer, intent(out) :: status !! 0 valid; 1 invalid option; 2 NaN; 3 result mismatch
        integer :: i
        character(len=9) :: policy

        status = 1
        if (order < 1 .or. order > 4) return
        call prepare_columns(x,nan_policy,policy,status)
        if (status /= 0) return
        allocate(value(size(x,2)))
        do i=1,size(x,2)
            value(i) = kstat_vector(x(:,i),order,policy)
        end do
    end subroutine slices_kstat

    pure subroutine slices_kstatvar(x, order, nan_policy, value, status)
        !! Evaluate kstatvar independently for each observation column.
        !! n_obs=size(x,1), n_slices=size(x,2); both may be zero.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observations by column
        integer, intent(in) :: order !! kstat order 1..4; kstatvar order 1..2
        integer, intent(in) :: nan_policy !! 0 native; 1 omit NaNs; 2 reject input NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); native statistic by column
        integer, intent(out) :: status !! 0 valid; 1 invalid option; 2 NaN; 3 result mismatch
        integer :: i
        character(len=9) :: policy

        status = 1
        if (order < 1 .or. order > 2) return
        call prepare_columns(x,nan_policy,policy,status)
        if (status /= 0) return
        allocate(value(size(x,2)))
        do i=1,size(x,2)
            value(i) = kstatvar_vector(x(:,i),order,policy)
        end do
    end subroutine slices_kstatvar

    pure subroutine circular_slices(x,stat_kind,high,low,normalize,nan_policy,value,status)
        !! n_obs=size(x,1), n_slices=size(x,2); zero extents are permitted.
        !! Reject unsafe periods before native calls; infinite observations give numerical NaNs.
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        integer, intent(in) :: stat_kind !! native mean, variance or standard deviation selector
        real(dp), intent(in) :: high !! finite upper boundary
        real(dp), intent(in) :: low !! finite lower boundary
        integer, intent(in) :: normalize !! 0 angle units; 1 dimensionless
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit NaNs; 2 reject input NaNs
        real(dp), allocatable, intent(out) :: value(:) !! shape (n_slices); circular statistics
        integer, intent(out) :: status !! 0 valid; 1 invalid option; 2 NaN rejected
        real(dp) :: period
        real(dp) :: scale
        character(len=9) :: policy
        integer :: i

        status = 1
        if (stat_kind < circular_kind_mean .or. stat_kind > circular_kind_std) return
        if (normalize < 0 .or. normalize > 1) return
        if (.not. ieee_is_finite(high) .or. .not. ieee_is_finite(low)) return
        if (high <= low) return
        period = high-low
        if (.not. ieee_is_finite(period)) return
        if (period < tiny(1.0_dp)) return
        scale = (2.0_dp*scifort_pi)/period
        if (.not. ieee_is_finite(scale)) return
        call prepare_columns(x,nan_policy,policy,status)
        if (status /= 0) return
        allocate(value(size(x,2)))
        do i=1,size(x,2)
            if (any(.not. ieee_is_finite(x(:,i)) .and. .not. ieee_is_nan(x(:,i)))) then
                value(i) = quiet_nan(0.0_dp)
            else
                if (scale > 1.0_dp) then
                    if (any(abs(x(:,i)) > huge(1.0_dp)/scale)) then
                        value(i) = quiet_nan(0.0_dp)
                        cycle
                    end if
                end if
                value(i) = circular_vector(x(:,i),stat_kind,high,low,policy,normalize == 1)
            end if
        end do
    end subroutine circular_slices

    pure subroutine prepare_columns(x,nan_policy,policy,status)
        !! n_obs=size(x,1), n_slices=size(x,2); zero extents are permitted.
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        integer, intent(in) :: nan_policy !! 0 native; 1 omit NaNs; 2 reject input NaNs
        character(len=9), intent(out) :: policy !! safe native propagate or omit policy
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
    end subroutine prepare_columns

end module scifort_rank_circular_kstat_bridge
