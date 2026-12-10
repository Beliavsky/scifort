! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
program test_binned_statistic_c_api
    use, intrinsic :: iso_c_binding, only : c_int, c_double, c_ptr, c_funloc, c_null_ptr
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_binned_statistic
    use scifort_c_api_generated_binned_statistic
    implicit none
    real(dp), allocatable :: sample(:,:), ranges(:,:), input_edges(:,:), actual(:,:), edges(:,:)
    real(dp) :: values(6,2)
    real(dp), allocatable :: expected(:)
    integer(c_int), allocatable :: bins(:), ec(:), flags(:), counts(:), shape_value(:), ids(:), expanded(:,:)
    integer(c_int) :: states(2), status
    integer :: family, d, nc, code, k, q, i, j
    type(binned_statistic_result) :: one
    type(binned_statistic_2d_result) :: two
    type(binned_statistic_dd_result) :: many
    character(len=6), parameter :: names(0:7) = &
        [character(len=6) :: '', 'mean', 'std', 'median', 'count', 'sum', 'min', 'max']
    values(:,1) = [1.0_dp,2.0_dp,4.0_dp,5.0_dp,7.0_dp,8.0_dp]
    values(:,2) = [-1.0_dp,3.0_dp,0.0_dp,9.0_dp,-3.0_dp,2.0_dp]
    do family=1,3
        d = family
        nc = 2**d
        allocate(sample(6,d),ranges(2,d),input_edges(0,d),actual(nc,2),edges(3,d))
        allocate(bins(d),ec(d),flags(d),counts(d),shape_value(d),ids(6),expanded(d,6))
        do k=1,d
            sample(:,k) = [-0.1_dp,0.2_dp,0.9_dp,1.0_dp,2.0_dp,2.1_dp]
            ranges(:,k) = [0.0_dp,2.0_dp]
        end do
        bins = 2
        ec = 3
        flags = 0
        do code=0,7
            actual = -999
            edges = -999
            counts = -999
            shape_value = -999
            ids = -999
            expanded = -999
            states = -999
            select case(family)
            case(1)
                if (code == 0) then
                    call scifort_binned_statistic_1d_callback_f64( &
                        6_c_int,int(d,c_int),6_c_int,2_c_int,2_c_int,0_c_int,int(nc,c_int),3_c_int, &
                        sample,values,bins,ranges,1_c_int,input_edges,ec,flags,int(nc,c_int),3_c_int, &
                        c_funloc(c_summary),c_null_ptr,actual,edges,counts,shape_value,ids,expanded,states,status)
                else
                    call scifort_binned_statistic_1d_f64( &
                        6_c_int,int(d,c_int),6_c_int,2_c_int,2_c_int,0_c_int,int(nc,c_int),3_c_int, &
                        sample,values,bins,ranges,1_c_int,input_edges,ec,flags,int(nc,c_int),3_c_int, &
                        int(code,c_int),actual,edges,counts,shape_value,ids,expanded,states,status)
                end if
            case(2)
                if (code == 0) then
                    call scifort_binned_statistic_2d_callback_f64( &
                        6_c_int,int(d,c_int),6_c_int,2_c_int,2_c_int,0_c_int,int(nc,c_int),3_c_int, &
                        sample,values,bins,ranges,1_c_int,input_edges,ec,flags,int(nc,c_int),3_c_int, &
                        c_funloc(c_summary),c_null_ptr,actual,edges,counts,shape_value,ids,expanded,states,status)
                else
                    call scifort_binned_statistic_2d_f64( &
                        6_c_int,int(d,c_int),6_c_int,2_c_int,2_c_int,0_c_int,int(nc,c_int),3_c_int, &
                        sample,values,bins,ranges,1_c_int,input_edges,ec,flags,int(nc,c_int),3_c_int, &
                        int(code,c_int),actual,edges,counts,shape_value,ids,expanded,states,status)
                end if
            case(3)
                if (code == 0) then
                    call scifort_binned_statistic_dd_callback_f64( &
                        6_c_int,int(d,c_int),6_c_int,2_c_int,2_c_int,0_c_int,int(nc,c_int),3_c_int, &
                        sample,values,bins,ranges,1_c_int,input_edges,ec,flags,int(nc,c_int),3_c_int, &
                        c_funloc(c_summary),c_null_ptr,actual,edges,counts,shape_value,ids,expanded,states,status)
                else
                    call scifort_binned_statistic_dd_f64( &
                        6_c_int,int(d,c_int),6_c_int,2_c_int,2_c_int,0_c_int,int(nc,c_int),3_c_int, &
                        sample,values,bins,ranges,1_c_int,input_edges,ec,flags,int(nc,c_int),3_c_int, &
                        int(code,c_int),actual,edges,counts,shape_value,ids,expanded,states,status)
                end if
            end select
            if (status /= 0 .or. any(states /= 0)) error stop 1
            if (any(counts /= 3) .or. any(shape_value /= 2)) error stop 2
            do q=1,2
                select case(family)
                case(1)
                    if (code == 0) then
                        one = binned_statistic(sample(:,1),values(:,q),bins=2,range=ranges(:,1),stat_func=summary)
                    else
                        one = binned_statistic(sample(:,1),values(:,q),names(code),bins=2,range=ranges(:,1))
                    end if
                    expected = one%statistic
                    if (any(ids /= one%binnumber)) error stop 3
                    if (any(expanded(1,:) /= one%binnumber)) error stop 4
                    if (any(edges(:,1) /= one%bin_edges)) error stop 5
                case(2)
                    if (code == 0) then
                        two = binned_statistic_2d(sample(:,1),sample(:,2),values(:,q), &
                            bins=bins,range=ranges,stat_func=summary)
                    else
                        two = binned_statistic_2d(sample(:,1),sample(:,2),values(:,q), &
                            names(code),bins=bins,range=ranges)
                    end if
                    if (allocated(expected)) deallocate(expected)
                    allocate(expected(nc))
                    do i=1,2
                        do j=1,2
                            expected((i-1)*2+j) = two%statistic(i,j)
                        end do
                    end do
                    if (any(ids /= two%binnumber)) error stop 6
                    if (any(expanded /= two%binnumber_expanded)) error stop 7
                    if (any(edges(:,1) /= two%x_edge) .or. any(edges(:,2) /= two%y_edge)) error stop 8
                case(3)
                    if (code == 0) then
                        many = binned_statistic_dd(sample,values(:,q),bins=bins,range=ranges,stat_func=summary)
                    else
                        many = binned_statistic_dd(sample,values(:,q),names(code),bins=bins,range=ranges)
                    end if
                    expected = many%statistic
                    if (any(ids /= many%binnumber)) error stop 9
                    if (any(expanded /= many%binnumber_expanded)) error stop 10
                    if (any(edges /= many%bin_edges)) error stop 11
                end select
                do i=1,nc
                    if (ieee_is_nan(expected(i)) .and. ieee_is_nan(actual(i,q))) cycle
                    if (actual(i,q) /= expected(i)) error stop 12
                end do
            end do
        end do
        deallocate(sample,ranges,input_edges,actual,edges,bins,ec,flags,counts,shape_value,ids,expanded)
    end do
    print '(a)', 'test_binned_statistic_c_api: PASS'
contains
    pure function summary(values) result(value)
        real(dp), intent(in) :: values(:) !! bin values; unrestricted length, including empty
        real(dp) :: value
        value = sum(values)
        if (size(values) == 0) value = 7.0_dp
    end function
    pure function c_summary(n,values,context) result(value) bind(c)
        integer(c_int), value, intent(in) :: n !! number of bin values, >= 0
        real(c_double), intent(in) :: values(*) !! borrowed bin values; first n entries
        type(c_ptr), value, intent(in) :: context !! unused caller context
        real(c_double) :: value
        value = sum(values(1:n))
        if (n == 0) value = 7.0_c_double
    end function
end program test_binned_statistic_c_api
