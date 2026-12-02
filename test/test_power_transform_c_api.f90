! SPDX-License-Identifier: MIT
program test_power_transform_c_api
    use, intrinsic :: iso_c_binding, only : c_int
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan
    use scifort_kinds, only : dp
    use scifort_power_transform_engine, only : boxcox_fit, yeojohnson_fit, &
        boxcox_llf_vector, yeojohnson_llf_vector, boxcox_normmax, &
        boxcox_normmax_all, yeojohnson_normmax
    use scifort_power_transform_bridge
    use scifort_c_api_generated_power_transform
    implicit none
    real(dp) :: x(6)=[0.5_dp,1.0_dp,2.0_dp,4.0_dp,8.0_dp,12.0_dp]
    real(dp) :: y(6), data(6,2), values(3), powers(3)=[-0.5_dp,0.0_dp,0.5_dp]
    real(dp) :: storage(1)=[0.0_dp], bracket(2)=[-2.0_dp,2.0_dp]
    real(dp) :: qnan
    real(dp) :: lmbda, native_lmbda, value, expected, pearson, mle, pair(2)
    real(dp), allocatable :: native_y(:)
    integer(c_int) :: status
    integer :: native_status, j

    qnan=ieee_value(0.0_dp,ieee_quiet_nan)
    data(:,1)=x
    data(:,2)=2.0_dp*x
    call boxcox_fit(x,native_y,native_lmbda)
    call scifort_boxcox_fit_f64(6_c_int,x,y,lmbda,status)
    if (status /= 0) stop 1
    call check(y,native_y)
    call check([lmbda],[native_lmbda])
    expected=boxcox_llf_vector(0.5_dp,x)
    call scifort_boxcox_llf_f64(6_c_int,x,0.5_dp,0_c_int,value,status)
    if (status /= 0) stop 2
    call check([value],[expected])
    expected=boxcox_llf_vector(qnan,x)
    call scifort_boxcox_llf_f64(6_c_int,x,qnan,0_c_int,value,status)
    if (status /= 0) stop 13
    call check([value],[expected])
    call scifort_boxcox_llf_columns_f64(6_c_int,2_c_int,data,0.5_dp,0_c_int,values(:2),status)
    if (status /= 0) stop 3
    do j=1,2
        expected=boxcox_llf_vector(0.5_dp,data(:,j))
        call check([values(j)],[expected])
    end do
    call scifort_boxcox_llf_grid_f64(6_c_int,3_c_int,x,powers,0_c_int,values,status)
    if (status /= 0) stop 4
    do j=1,3
        expected=boxcox_llf_vector(powers(j),x)
        call check([values(j)],[expected])
    end do
    expected=boxcox_normmax(x)
    call scifort_boxcox_normmax_f64(6_c_int,0_c_int,x,storage(:0),0_c_int,value,status)
    if (status /= 0) stop 5
    call check([value],[expected])
    expected=boxcox_normmax(x,brack=bracket,method='mle')
    call scifort_boxcox_normmax_f64(6_c_int,2_c_int,x,bracket,1_c_int,value,status)
    if (status /= 0) stop 6
    call check([value],[expected])
    call power_boxcox_fit(x,y(:5),lmbda,native_status)
    if (native_status /= 1) stop 7
    call power_boxcox_llf_columns(data,0.5_dp,0,values(:1),native_status)
    if (native_status /= 1) stop 8
    call power_boxcox_llf_grid(x,powers,0,values(:2),native_status)
    if (native_status /= 1) stop 9

    call yeojohnson_fit(x,native_y,native_lmbda)
    call scifort_yeojohnson_fit_f64(6_c_int,x,y,lmbda,status)
    if (status /= 0) stop 1
    call check(y,native_y)
    call check([lmbda],[native_lmbda])
    expected=yeojohnson_llf_vector(0.5_dp,x)
    call scifort_yeojohnson_llf_f64(6_c_int,x,0.5_dp,0_c_int,value,status)
    if (status /= 0) stop 2
    call check([value],[expected])
    expected=yeojohnson_llf_vector(qnan,x)
    call scifort_yeojohnson_llf_f64(6_c_int,x,qnan,0_c_int,value,status)
    if (status /= 0) stop 13
    call check([value],[expected])
    call scifort_yeojohnson_llf_columns_f64(6_c_int,2_c_int,data,0.5_dp,0_c_int,values(:2),status)
    if (status /= 0) stop 3
    do j=1,2
        expected=yeojohnson_llf_vector(0.5_dp,data(:,j))
        call check([values(j)],[expected])
    end do
    call scifort_yeojohnson_llf_grid_f64(6_c_int,3_c_int,x,powers,0_c_int,values,status)
    if (status /= 0) stop 4
    do j=1,3
        expected=yeojohnson_llf_vector(powers(j),x)
        call check([values(j)],[expected])
    end do
    expected=yeojohnson_normmax(x)
    call scifort_yeojohnson_normmax_f64(6_c_int,0_c_int,x,storage(:0),value,status)
    if (status /= 0) stop 5
    call check([value],[expected])
    expected=yeojohnson_normmax(x,brack=bracket)
    call scifort_yeojohnson_normmax_f64(6_c_int,2_c_int,x,bracket,value,status)
    if (status /= 0) stop 6
    call check([value],[expected])
    call power_yeojohnson_fit(x,y(:5),lmbda,native_status)
    if (native_status /= 1) stop 7
    call power_yeojohnson_llf_columns(data,0.5_dp,0,values(:1),native_status)
    if (native_status /= 1) stop 8
    call power_yeojohnson_llf_grid(x,powers,0,values(:2),native_status)
    if (native_status /= 1) stop 9

    pair=boxcox_normmax_all(x)
    call scifort_boxcox_normmax_all_f64(6_c_int,0_c_int,x,storage(:0),pearson,mle,status)
    if (status /= 0) stop 10
    call check([pearson,mle],pair)
    print *, 'power-transform native/C agreement passed'
contains
    subroutine check(actual,expected)
        !! Compare matching vectors including NaNs; n=size(actual)=size(expected)>=0.
        real(dp), intent(in) :: actual(:) !! shape (n); foreign calling-form values
        real(dp), intent(in) :: expected(:) !! shape (n); native reference values
        integer :: i

        if (size(actual) /= size(expected)) stop 11
        do i=1,size(actual)
            if (ieee_is_nan(actual(i)) .and. ieee_is_nan(expected(i))) cycle
            if (actual(i) /= expected(i)) stop 12
        end do
    end subroutine check
end program test_power_transform_c_api
