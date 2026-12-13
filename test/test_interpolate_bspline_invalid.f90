! SPDX-License-Identifier: MIT
program test_interpolate_bspline_invalid
    use scifort_kinds, only: dp
    use scifort_interpolate_bspline, only: bspline, make_interp_spline, &
        make_lsq_spline, lsq_univariate_spline, bspline_design_matrix, &
        bspline_interpolator_type, bspline_array_interpolator_type
    implicit none
    type(bspline_interpolator_type) :: scalar
    type(bspline_array_interpolator_type) :: channels
    real(dp), allocatable :: matrix(:,:)
    real(dp) :: t(4), x(2), y(2), data(2,1)
    integer :: k, code, i
    integer, parameter :: bad_degrees(4) = [huge(0),huge(0)-1,-huge(0),-huge(0)-1]
    t = [0.0_dp,0.0_dp,1.0_dp,1.0_dp]
    x = [0.0_dp,1.0_dp]
    y = [2.0_dp,2.0_dp]
    data(:,1) = y
    do i=1,size(bad_degrees)
        k = bad_degrees(i)
        scalar = bspline(t,y,k,status=code)
        call check(code==1 .and. .not.scalar%valid(),'explicit scalar degree')
        channels = bspline(t,data,k,status=code)
        call check(code==1 .and. .not.channels%valid(),'explicit channel degree')
        matrix = bspline_design_matrix(x,t,k,status=code)
        call check(code==1 .and. size(matrix)==0,'design matrix degree')
        channels = make_interp_spline(x,data,k=k,bc_type='periodic',status=code)
        call check(code==1 .and. .not.channels%valid(),'periodic channel degree')
        scalar = make_lsq_spline(x,y,t,k=k,status=code)
        call check(code==1 .and. .not.scalar%valid(),'complete knot fit degree')
        scalar = lsq_univariate_spline(x,y,[real(dp)::],k=k,status=code)
        call check(code==1 .and. .not.scalar%valid(),'interior knot fit degree')
    end do
    scalar = bspline([real(dp)::],y,0,status=code)
    call check(code==1 .and. .not.scalar%valid(),'empty knots')
    scalar = bspline([0.0_dp],y,0,status=code)
    call check(code==1 .and. .not.scalar%valid(),'one knot')
    scalar = bspline(t,y,1,status=code)
    call check(code==0 .and. scalar%valid(),'ordinary constructor')
    call check(abs(scalar%evaluate(0.5_dp)-2.0_dp)<1.0e-14_dp,'ordinary value')
    print *, 'test_interpolate_bspline_invalid: PASS'
contains
    subroutine check(ok, message)
        logical, intent(in) :: ok !! assertion result
        character(len=*), intent(in) :: message !! failing assertion label
        if (.not.ok) then
            print *, 'FAIL ',message
            error stop 1
        end if
    end subroutine check
end program test_interpolate_bspline_invalid
