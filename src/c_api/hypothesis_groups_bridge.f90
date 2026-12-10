! SPDX-License-Identifier: MIT
module scifort_hypothesis_groups_bridge
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_hypothesis_extended, only : sample_group, &
        f_oneway, bartlett, levene, fligner, kruskal, friedmanchisquare, &
        f_oneway_result, bartlett_result, levene_result, fligner_result, &
        kruskal_result, friedmanchisquare_result
    implicit none
    private
    public :: slices_f_oneway, slices_bartlett, slices_levene, slices_fligner
    public :: slices_kruskal, slices_friedmanchisquare
contains

    subroutine slices_f_oneway(values,lengths,equal_var,nan_policy,statistic,pvalue,status)
        !! Independent groups; n_groups>=2; zero lengths yield native NaNs.
        !! @dimension n_values = size(values,1)
        !! @dimension n_groups = size(lengths)
        !! @dimension n_slices = size(values,2)
        !! @require n_values >= 0
        !! @require n_groups >= 2
        !! @require n_slices >= 0
        real(dp), intent(in) :: values(:, :) !! shape (n_values,n_slices); concatenated groups
        integer, intent(in) :: lengths(:) !! shape (n_groups); nonnegative lengths; sum=n_values
        integer, intent(in) :: equal_var !! 0 Welch ANOVA; 1 classical ANOVA
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit within groups; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native upper-tail p-value
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        call independent_groups(values,lengths,1,equal_var,0,0.05_dp, &
            nan_policy,statistic,pvalue,status)
    end subroutine slices_f_oneway

    subroutine slices_bartlett(values,lengths,nan_policy,statistic,pvalue,status)
        !! Independent groups; n_groups>=2; zero lengths yield native NaNs.
        !! @dimension n_values = size(values,1)
        !! @dimension n_groups = size(lengths)
        !! @dimension n_slices = size(values,2)
        !! @require n_values >= 0
        !! @require n_groups >= 2
        !! @require n_slices >= 0
        real(dp), intent(in) :: values(:, :) !! shape (n_values,n_slices); concatenated groups
        integer, intent(in) :: lengths(:) !! shape (n_groups); nonnegative lengths; sum=n_values
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit within groups; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native upper-tail p-value
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        call independent_groups(values,lengths,2,1,0,0.05_dp, &
            nan_policy,statistic,pvalue,status)
    end subroutine slices_bartlett

    subroutine slices_levene(values,lengths,center_code,proportiontocut,nan_policy,statistic,pvalue,status)
        !! Independent groups; n_groups>=2; zero lengths yield native NaNs.
        !! @dimension n_values = size(values,1)
        !! @dimension n_groups = size(lengths)
        !! @dimension n_slices = size(values,2)
        !! @require n_values >= 0
        !! @require n_groups >= 2
        !! @require n_slices >= 0
        real(dp), intent(in) :: values(:, :) !! shape (n_values,n_slices); concatenated groups
        integer, intent(in) :: lengths(:) !! shape (n_groups); nonnegative lengths; sum=n_values
        integer, intent(in) :: center_code !! 0 median; 1 mean; 2 trimmed center
        real(dp), intent(in) :: proportiontocut !! finite fraction trimmed from each tail of center calculation, in [0,0.5)
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit within groups; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native upper-tail p-value
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        call independent_groups(values,lengths,3,1,center_code,proportiontocut, &
            nan_policy,statistic,pvalue,status)
    end subroutine slices_levene

    subroutine slices_fligner(values,lengths,center_code,proportiontocut,nan_policy,statistic,pvalue,status)
        !! Independent groups; n_groups>=2; zero lengths yield native NaNs.
        !! @dimension n_values = size(values,1)
        !! @dimension n_groups = size(lengths)
        !! @dimension n_slices = size(values,2)
        !! @require n_values >= 0
        !! @require n_groups >= 2
        !! @require n_slices >= 0
        real(dp), intent(in) :: values(:, :) !! shape (n_values,n_slices); concatenated groups
        integer, intent(in) :: lengths(:) !! shape (n_groups); nonnegative lengths; sum=n_values
        integer, intent(in) :: center_code !! 0 median; 1 mean; 2 trimmed center
        real(dp), intent(in) :: proportiontocut !! finite fraction trimmed from each tail of center calculation, in [0,0.5)
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit within groups; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native upper-tail p-value
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        call independent_groups(values,lengths,4,1,center_code,proportiontocut, &
            nan_policy,statistic,pvalue,status)
    end subroutine slices_fligner

    subroutine slices_kruskal(values,lengths,nan_policy,statistic,pvalue,status)
        !! Independent groups; n_groups>=2; zero lengths yield native NaNs.
        !! @dimension n_values = size(values,1)
        !! @dimension n_groups = size(lengths)
        !! @dimension n_slices = size(values,2)
        !! @require n_values >= 0
        !! @require n_groups >= 2
        !! @require n_slices >= 0
        real(dp), intent(in) :: values(:, :) !! shape (n_values,n_slices); concatenated groups
        integer, intent(in) :: lengths(:) !! shape (n_groups); nonnegative lengths; sum=n_values
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit within groups; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native upper-tail p-value
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        call independent_groups(values,lengths,5,1,0,0.05_dp, &
            nan_policy,statistic,pvalue,status)
    end subroutine slices_kruskal

    subroutine independent_groups(values,lengths,method,equal_var,center_code,proportiontocut, &
            nan_policy,statistic,pvalue,status)
        !! nv=size(values,1), ng=size(lengths)>=2, ns=size(values,2); empty extents permitted.
        !! lengths are nonnegative and sum to nv. Outputs allocated only after validation.
        real(dp), intent(in) :: values(:, :) !! shape (nv,ns); packed independent groups
        integer, intent(in) :: lengths(:) !! shape (ng); group lengths
        integer, intent(in) :: method !! 1 ANOVA; 2 Bartlett; 3 Levene; 4 Fligner; 5 Kruskal
        integer, intent(in) :: equal_var !! 0 Welch; 1 classical ANOVA
        integer, intent(in) :: center_code !! 0 median; 1 mean; 2 trimmed center
        real(dp), intent(in) :: proportiontocut !! finite center trim fraction in [0,0.5)
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit within groups; 2 reject
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (ns); native statistics
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (ns); native probabilities
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        type(sample_group), allocatable :: groups(:)
        type(f_oneway_result) :: a
        type(bartlett_result) :: b
        type(levene_result) :: l
        type(fligner_result) :: f
        type(kruskal_result) :: k
        integer :: i, j, first, last, total, ng
        character(len=7) :: center

        status = 1
        ng = size(lengths)
        if (ng < 2 .or. nan_policy < 0 .or. nan_policy > 2) return
        if (equal_var < 0 .or. equal_var > 1) return
        if (center_code < 0 .or. center_code > 2) return
        if (.not. ieee_is_finite(proportiontocut)) return
        if (proportiontocut < 0.0_dp .or. proportiontocut >= 0.5_dp) return
        if (size(values,1) > huge(0)/2) return
        total = 0
        do j=1,ng
            if (lengths(j) < 0 .or. lengths(j) > size(values,1)-total) return
            total = total+lengths(j)
        end do
        if (total /= size(values,1)) return
        if (method == 5 .and. total > 1290) return
        if (method == 1 .and. equal_var == 0) then
            if (ng > huge(0)/ng) return
        end if
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(values))) return
        end if
        center = 'median'
        if (center_code == 1) center = 'mean'
        if (center_code == 2) center = 'trimmed'
        allocate(groups(ng),statistic(size(values,2)),pvalue(size(values,2)))
        do i=1,size(values,2)
            first = 1
            do j=1,ng
                last = first+lengths(j)-1
                if (nan_policy == 1) then
                    groups(j)%values = pack(values(first:last,i), &
                        .not. ieee_is_nan(values(first:last,i)))
                else
                    groups(j)%values = values(first:last,i)
                end if
                first = last+1
            end do
            select case (method)
            case (1)
                a = f_oneway(groups,equal_var == 1)
                statistic(i) = a%statistic
                pvalue(i) = a%pvalue
            case (2)
                b = bartlett(groups)
                statistic(i) = b%statistic
                pvalue(i) = b%pvalue
            case (3)
                l = levene(groups,trim(center),proportiontocut)
                statistic(i) = l%statistic
                pvalue(i) = l%pvalue
            case (4)
                f = fligner(groups,trim(center),proportiontocut)
                statistic(i) = f%statistic
                pvalue(i) = f%pvalue
            case (5)
                k = kruskal(groups)
                statistic(i) = k%statistic
                pvalue(i) = k%pvalue
            end select
        end do
        status = 0
    end subroutine independent_groups

    subroutine slices_friedmanchisquare(samples,nan_policy,statistic,pvalue,status)
        !! Equal-length paired conditions. Omission removes whole subject columns.
        !! @dimension n_groups = size(samples,1)
        !! @dimension n_subjects = size(samples,2)
        !! @dimension n_slices = size(samples,3)
        !! @require n_groups >= 3
        !! @require n_subjects >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: samples(:, :, :) !! shape (n_groups,n_subjects,n_slices); paired values
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit whole subjects; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); Friedman statistics
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); chi-square p-values
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        type(friedmanchisquare_result) :: r
        real(dp), allocatable :: paired(:, :)
        logical, allocatable :: keep(:)
        integer :: k, n, product, i, j

        status = 1
        k = size(samples,1)
        n = size(samples,2)
        if (k < 3 .or. k > 1290 .or. nan_policy < 0 .or. nan_policy > 2) return
        product = k*(k*k-1)
        if (n > huge(0)/product) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(samples))) return
        end if
        allocate(statistic(size(samples,3)),pvalue(size(samples,3)))
        do i=1,size(samples,3)
            keep = .not. any(ieee_is_nan(samples(:,:,i)),dim=1)
            if (nan_policy /= 1) keep = .true.
            allocate(paired(k,count(keep)))
            do j=1,k
                paired(j,:) = pack(samples(j,:,i),keep)
            end do
            r = friedmanchisquare(paired)
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            deallocate(paired)
        end do
        status = 0
    end subroutine slices_friedmanchisquare
end module scifort_hypothesis_groups_bridge
