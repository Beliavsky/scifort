! SPDX-License-Identifier: MIT
program test_probability_plot_c_api
    use, intrinsic :: iso_c_binding, only : c_int
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_probability_plot, only : probplot, ppcc_max, ppcc_plot, &
        boxcox_normplot, yeojohnson_normplot
    use scifort_probability_plot_bridge, only : plot_probplot, plot_ppcc_plot, &
        plot_boxcox_normplot, plot_yeojohnson_normplot
    use scifort_c_api_generated_probability_plot
    implicit none
    real(dp) :: x(6)=[1.0_dp,2.0_dp,4.0_dp,8.0_dp,16.0_dp,32.0_dp]
    real(dp) :: empty_storage(1)=[0.0_dp]
    real(dp) :: q(6),y(6),g(5),r(5),s,t,c,ss,tt,cc,v,w
    real(dp), allocatable :: a(:),b(:)
    integer(c_int) :: status,used
    integer :: native_status, i

    call probplot(x,a,b,s,t,c)
    call scifort_probplot_f64(6_c_int,0_c_int,x,empty_storage(:0),1_c_int,1_c_int,q,y,ss,tt,cc,status)
    if (status /= 0) stop 1
    call check(q,a)
    call check(y,b)
    call check([s,t,c],[ss,tt,cc])
    v=ppcc_max(x)
    call scifort_ppcc_max_f64(6_c_int,0_c_int,x,empty_storage(:0),6_c_int,w,status)
    if (status /= 0) stop 2
    call check([v],[w])
    call ppcc_plot(x,-0.5_dp,0.5_dp,a,b,n=5)
    call scifort_ppcc_plot_f64(6_c_int,5_c_int,x,-0.5_dp,0.5_dp,6_c_int,g,r,used,status)
    if (status /= 0 .or. used /= 5) stop 3
    call check(g,a)
    call check(r,b)
    call boxcox_normplot(x,-1.0_dp,2.0_dp,a,b,n=5)
    call scifort_boxcox_normplot_f64(6_c_int,5_c_int,x,-1.0_dp,2.0_dp,g,r,used,status)
    if (status /= 0 .or. used /= 5) stop 4
    call check(g,a)
    call check(r,b)
    call yeojohnson_normplot(x,-1.0_dp,2.0_dp,a,b,n=5)
    call scifort_yeojohnson_normplot_f64(6_c_int,5_c_int,x,-1.0_dp,2.0_dp,g,r,used,status)
    if (status /= 0 .or. used /= 5) stop 5
    call check(g,a)
    call check(r,b)
    call plot_probplot(x,empty_storage(:0),1,1,q(:5),y,s,t,c,native_status)
    if (native_status /= 1) stop 6
    call plot_ppcc_plot(x,0.0_dp,1.0_dp,6,g,r(:4),i,native_status)
    if (native_status /= 1) stop 7
    call plot_boxcox_normplot(x,0.0_dp,1.0_dp,g,r(:4),i,native_status)
    if (native_status /= 1) stop 8
    call plot_yeojohnson_normplot(x,0.0_dp,1.0_dp,g,r(:4),i,native_status)
    if (native_status /= 1) stop 9
    print *, 'probability plot native/C agreement passed'
contains
    subroutine check(actual,expected)
        !! Compare matching result vectors, including native NaNs.
        !! n=size(actual)=size(expected)>=0; empty inputs are permitted.
        real(dp), intent(in) :: actual(:) !! shape (n); transported results
        real(dp), intent(in) :: expected(:) !! shape (n); native reference values
        integer :: j

        if (size(actual) /= size(expected)) stop 10
        do j=1,size(actual)
            if (ieee_is_nan(actual(j)) .and. ieee_is_nan(expected(j))) cycle
            if (actual(j) /= expected(j)) stop 11
        end do
    end subroutine check
end program test_probability_plot_c_api
