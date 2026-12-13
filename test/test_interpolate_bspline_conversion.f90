! SPDX-License-Identifier: MIT
program test_interpolate_bspline_conversion
    use scifort_kinds, only: dp
    use scifort_interpolate, only: bspline, bspline_interpolator_type, &
        bspline_array_interpolator_type, ppoly_from_spline, ppoly_type
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
    implicit none
    type(bspline_interpolator_type) :: source, reference
    type(bspline_array_interpolator_type) :: channels, reference_channels
    type(ppoly_type) :: power
    real(dp) :: t(8), c(5), cube(5,2), query(25), answer(2)
    integer :: i, code, mode
    t = [-2.0_dp,-1.0_dp,0.0_dp,1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp]
    c = [1.0_dp,2.0_dp,0.0_dp,4.0_dp,3.0_dp]
    cube(:,1) = c
    cube(:,2) = 2.0_dp*c
    query = [(real(i,dp)/3.0_dp-2.0_dp,i=0,24)]
    reference = bspline(t,c,2)
    reference_channels = bspline(t,cube,2)
    do mode=0,1
        source = bspline(t,c,2,extrapolate=.false.,periodic=mode==1)
        power = ppoly_from_spline(source,status=code)
        call check(code==0 .and. power%valid(),'scalar flag-independent conversion')
        call check(all(ieee_is_finite(power%coefficients())),'finite scalar coefficients')
        call check(maxval(abs(power%values(query)-reference%evaluate(query)))<1.0e-10_dp, &
            'scalar polynomial values')
        if (mode==0) call check(ieee_is_nan(source%evaluate(-1.0_dp)),'source flags preserved')
        channels = bspline(t,cube,2,extrapolate=.false.,periodic=mode==1)
        power = ppoly_from_spline(channels,status=code)
        call check(code==0 .and. power%valid(),'channel flag-independent conversion')
        call check(all(ieee_is_finite(power%coefficients())),'finite channel coefficients')
        do i=1,size(query)
            answer = power%evaluate(query(i))
            call check(maxval(abs(answer-reference_channels%evaluate(query(i))))<1.0e-10_dp, &
                'channel polynomial values')
        end do
    end do
    print *, 'test_interpolate_bspline_conversion: PASS'
contains
    subroutine check(ok, message)
        logical, intent(in) :: ok !! assertion result
        character(len=*), intent(in) :: message !! failing assertion label
        if (.not.ok) then
            print *, 'FAIL ',message
            error stop 1
        end if
    end subroutine check
end program test_interpolate_bspline_conversion
