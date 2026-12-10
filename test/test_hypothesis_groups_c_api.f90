! SPDX-License-Identifier: MIT
program test_hypothesis_groups_c_api
    use, intrinsic :: iso_c_binding, only : c_double, c_int
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan
    use scifort_hypothesis_extended, only : sample_group, &
        f_oneway, bartlett, levene, fligner, kruskal, friedmanchisquare, &
        f_oneway_result, bartlett_result, levene_result, fligner_result, &
        kruskal_result, friedmanchisquare_result
    use scifort_c_api_generated_hypothesis_groups
    implicit none
    real(c_double) :: values(18,2), paired(3,6,2), statistic(2), pvalue(2), fraction
    integer(c_int) :: lengths(3), status, flag, center, policy
    integer :: i, j
    character(len=7) :: center_name
    type(sample_group) :: groups(3)
    type(f_oneway_result) :: r_f_oneway
    type(bartlett_result) :: r_bartlett
    type(levene_result) :: r_levene
    type(fligner_result) :: r_fligner
    type(kruskal_result) :: r_kruskal
    type(friedmanchisquare_result) :: r_friedmanchisquare
    lengths = [6,6,6]
    do i=1,18
        values(i,1) = sin(real(i,c_double))+real(i,c_double)/3
    end do
    values(:,2) = cos(values(:,1))+values(:,1)**2
    do i=1,2
        do j=1,3
            paired(j,:,i) = values(6*j-5:6*j,i)
        end do
    end do
    fraction = 0.2_c_double
    do policy=0,1
        if (policy == 1) then
            values(2,1) = ieee_value(0.0_c_double,ieee_quiet_nan)
            paired(1,2,1) = values(2,1)
        end if
        do flag=0,1
            call scifort_f_oneway_slices_f64(18_c_int,3_c_int,2_c_int,values,lengths,flag, &
                policy,statistic,pvalue,status)
            call success()
            do i=1,2
                call prepare_groups(i,policy)
                r_f_oneway = f_oneway(groups,flag == 1)
                call check(statistic(i),r_f_oneway%statistic)
                call check(pvalue(i),r_f_oneway%pvalue)
            end do
        end do
        call scifort_bartlett_slices_f64(18_c_int,3_c_int,2_c_int,values,lengths, &
            policy,statistic,pvalue,status)
        call success()
        do i=1,2
            call prepare_groups(i,policy)
            r_bartlett = bartlett(groups)
            call check(statistic(i),r_bartlett%statistic)
            call check(pvalue(i),r_bartlett%pvalue)
        end do
        call scifort_kruskal_slices_f64(18_c_int,3_c_int,2_c_int,values,lengths, &
            policy,statistic,pvalue,status)
        call success()
        do i=1,2
            call prepare_groups(i,policy)
            r_kruskal = kruskal(groups)
            call check(statistic(i),r_kruskal%statistic)
            call check(pvalue(i),r_kruskal%pvalue)
        end do
        do center=0,2
            center_name = 'median'
            if (center == 1) center_name = 'mean'
            if (center == 2) center_name = 'trimmed'
            call scifort_levene_slices_f64(18_c_int,3_c_int,2_c_int,values,lengths, &
                center,fraction,policy,statistic,pvalue,status)
            call success()
            do i=1,2
                call prepare_groups(i,policy)
                r_levene = levene(groups,trim(center_name),fraction)
                call check(statistic(i),r_levene%statistic)
                call check(pvalue(i),r_levene%pvalue)
            end do
            call scifort_fligner_slices_f64(18_c_int,3_c_int,2_c_int,values,lengths, &
                center,fraction,policy,statistic,pvalue,status)
            call success()
            do i=1,2
                call prepare_groups(i,policy)
                r_fligner = fligner(groups,trim(center_name),fraction)
                call check(statistic(i),r_fligner%statistic)
                call check(pvalue(i),r_fligner%pvalue)
            end do
        end do
        call scifort_friedmanchisquare_slices_f64(3_c_int,6_c_int,2_c_int,paired, &
            policy,statistic,pvalue,status)
        call success()
        do i=1,2
            if (policy == 1 .and. i == 1) then
                r_friedmanchisquare = friedmanchisquare(paired(:,[1,3,4,5,6],i))
            else
                r_friedmanchisquare = friedmanchisquare(paired(:,:,i))
            end if
            call check(statistic(i),r_friedmanchisquare%statistic)
            call check(pvalue(i),r_friedmanchisquare%pvalue)
        end do
    end do
    print '(a)', 'multi-sample native/C: PASS'
contains
    subroutine prepare_groups(column,nan_policy)
        integer, intent(in) :: column !! test batch column, 1 or 2
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit independently
        integer :: g
        do g=1,3
            groups(g)%values = values(6*g-5:6*g,column)
            if (nan_policy == 1) then
                groups(g)%values = pack(groups(g)%values,.not. ieee_is_nan(groups(g)%values))
            end if
        end do
    end subroutine prepare_groups
    subroutine success()
        if (status /= 0) error stop 'unexpected C status'
    end subroutine success
    subroutine check(actual,expected)
        real(c_double), intent(in) :: actual !! C adapter result
        real(c_double), intent(in) :: expected !! direct native result
        if (ieee_is_nan(actual) .and. ieee_is_nan(expected)) return
        if (actual /= expected) error stop 'native/C disagreement'
    end subroutine check
end program test_hypothesis_groups_c_api
