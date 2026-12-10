! SPDX-License-Identifier: MIT
module scifort_descriptive_results_bridge
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_descriptive_summary_engine, only : mode, describe
    use scifort_descriptive_proportion_trim_engine, only : proportion_trim_all_assumed_rank, &
        trim_mode_both, trim_mode_left, trim_mode_right
    implicit none
    private
    public :: slices_mode, slices_describe, slices_trimboth, slices_trim1
contains

    pure subroutine slices_mode( &
        x,nan_policy,mode_value,count_value,status)
        !! n_obs=size(x,1), n_slices=size(x,2); zero column counts are permitted.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        !! @require n_obs >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        integer, intent(in) :: nan_policy !! 0 native; 1 omit; 2 reject input NaNs
        real(dp), allocatable, intent(out) :: mode_value(:) !! shape (n_slices); modal value; smallest wins a tie
        integer, allocatable, intent(out) :: count_value(:) !! shape (n_slices); modal count
        integer, intent(out) :: status !! 0 valid; 1 invalid option/shape; 2 NaN rejected
        character(len=9) :: policy

        status = 1
        if (size(x,1) == huge(0)) return
        call prepare_columns(x,nan_policy,policy,status)
        if (status /= 0) return
        call mode(x,mode_value,count_value,axis=1,nan_policy=policy)
    end subroutine slices_mode

    pure subroutine slices_describe( &
        x,ddof,bias,nan_policy,nobs,minimum,maximum,mean_value,variance,skewness,kurtosis,status)
        !! n_obs=size(x,1), n_slices=size(x,2); input must be nonempty.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 1
        !! @require n_obs >= 1
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        integer, intent(in) :: ddof !! nonnegative variance divisor adjustment
        integer, intent(in) :: bias !! 0 corrected skew/kurtosis; 1 biased estimators
        integer, intent(in) :: nan_policy !! 0 native; 1 omit; 2 reject input NaNs
        integer, allocatable, intent(out) :: nobs(:) !! shape (n_slices); selected observation count
        real(dp), allocatable, intent(out) :: minimum(:) !! shape (n_slices); selected minimum
        real(dp), allocatable, intent(out) :: maximum(:) !! shape (n_slices); selected maximum
        real(dp), allocatable, intent(out) :: mean_value(:) !! shape (n_slices); native mean
        real(dp), allocatable, intent(out) :: variance(:) !! shape (n_slices); native variance
        real(dp), allocatable, intent(out) :: skewness(:) !! shape (n_slices); native skewness
        real(dp), allocatable, intent(out) :: kurtosis(:) !! shape (n_slices); native Fisher kurtosis
        integer, intent(out) :: status !! 0 valid; 1 invalid option/shape; 2 NaN rejected
        character(len=9) :: policy

        status = 1
        if (size(x) == 0 .or. ddof < 0 .or. bias < 0 .or. bias > 1) return
        call prepare_columns(x,nan_policy,policy,status)
        if (status /= 0) return
        call describe(x,nobs,minimum,maximum,mean_value,variance,skewness,kurtosis, &
            axis=1,ddof=ddof,bias=bias == 1,nan_policy=policy)
    end subroutine slices_describe

    pure subroutine slices_trimboth( &
        x,proportiontocut,value,status)
        !! n_obs=size(x,1), n_slices=size(x,2); zero column counts are permitted.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        !! @require n_obs >= 0
        !! n_keep is computed from the fraction, except empty inputs preserve the input extent.
        !! @dimension n_keep = size(value,1)
        !! @require n_keep >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        real(dp), intent(in) :: proportiontocut !! fraction removed per selected tail
        real(dp), allocatable, intent(out) :: value(:, :) !! shape (n_keep,n_slices); sorted retained observations
        integer, intent(out) :: status !! 0 valid; 1 invalid option/shape; 2 NaN rejected

        call trim_columns(x,proportiontocut,trim_mode_both,value,status)
    end subroutine slices_trimboth

    pure subroutine slices_trim1( &
        x,proportiontocut,tail_code,value,status)
        !! n_obs=size(x,1), n_slices=size(x,2); zero column counts are permitted.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_slices >= 0
        !! @require n_obs >= 0
        !! n_keep is computed from the fraction, except empty inputs preserve the input extent.
        !! @dimension n_keep = size(value,1)
        !! @require n_keep >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        real(dp), intent(in) :: proportiontocut !! fraction removed per selected tail
        integer, intent(in) :: tail_code !! 1 left tail; 2 right tail
        real(dp), allocatable, intent(out) :: value(:, :) !! shape (n_keep,n_slices); sorted retained observations
        integer, intent(out) :: status !! 0 valid; 1 invalid option/shape; 2 NaN rejected

        status = 1
        if (tail_code < 1 .or. tail_code > 2) return
        call trim_columns(x,proportiontocut, &
            merge(trim_mode_left,trim_mode_right,tail_code == 1),value,status)
    end subroutine slices_trim1

    pure subroutine trim_columns(x,proportiontocut,trim_kind,value,status)
        !! n_obs=size(x,1), n_slices=size(x,2); both may be zero.
        !! Nonempty input keeps n_obs-2*floor(p*n_obs) values for both tails, else n_obs-floor(p*n_obs).
        !! Empty inputs retain the input shape; n_keep is the resulting first extent.
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        real(dp), intent(in) :: proportiontocut !! finite fraction in [0,0.5] for both tails, else [0,1]
        integer, intent(in) :: trim_kind !! native both/left/right selector
        real(dp), allocatable, intent(out) :: value(:, :) !! shape (n_keep,n_slices); sorted results
        integer, intent(out) :: status !! 0 valid; 1 invalid option; 3 native result mismatch
        real(dp), allocatable :: column(:)
        integer :: n_keep, cut, i

        status = 1
        if (trim_kind < trim_mode_both .or. trim_kind > trim_mode_right) return
        if (.not. ieee_is_finite(proportiontocut)) return
        if (proportiontocut < 0.0_dp .or. proportiontocut > 1.0_dp) return
        if (trim_kind == trim_mode_both .and. proportiontocut > 0.5_dp) return
        n_keep = size(x,1)
        if (size(x) /= 0) then
            cut = int(proportiontocut*real(size(x,1),dp))
            n_keep = size(x,1)-cut
            if (trim_kind == trim_mode_both) n_keep = n_keep-cut
        end if
        allocate(value(n_keep,size(x,2)))
        status = 0
        if (size(value) == 0) return
        do i=1,size(x,2)
            column = proportion_trim_all_assumed_rank(x(:,i),proportiontocut,trim_kind)
            if (size(column) /= n_keep) then
                status = 3
                return
            end if
            value(:,i) = column
        end do
    end subroutine trim_columns

    pure subroutine prepare_columns(x,nan_policy,policy,status)
        !! n_obs=size(x,1), n_slices=size(x,2); zero extents are permitted.
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        integer, intent(in) :: nan_policy !! 0 native; 1 omit; 2 reject input NaNs
        character(len=9), intent(out) :: policy !! safe native propagation or omission policy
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

end module scifort_descriptive_results_bridge
