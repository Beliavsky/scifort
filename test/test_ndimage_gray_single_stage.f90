! SPDX-License-Identifier: MIT
! Single-stage nonseparable morphology with permuted selected axes.
program test_ndimage_gray_single_stage
    use scifort_kinds, only : dp
    use scifort_ndimage, only : grey_erosion_nd, grey_dilation_nd, &
        ndimage_status_success, ndimage_status_invalid_input
    implicit none
    real(dp) :: x(3,2,4), y(3,2,4), expected(3,2,4), structure(2,3)
    logical :: footprint(2,3)
    integer :: i, status
    x=reshape([(real(i,dp),i=1,24)],shape(x))
    footprint=reshape([.true.,.true.,.false.,.true.,.true.,.false.],[2,3])
    structure=reshape([.2_dp,.4_dp,.1_dp,0.0_dp,-.3_dp,.6_dp],[2,3])
    ! Reference values: SciPy 1.15.3, binary64, nearest boundary mode.
    expected=reshape([ &
        0.8_dp, 1.8_dp, 2.6_dp, 3.8_dp, &
        4.8_dp, 5.6_dp, 0.8_dp, 1.8_dp, &
        2.6_dp, 3.8_dp, 4.8_dp, 5.6_dp, &
        6.8_dp, 7.8_dp, 8.6_dp, 9.800000000000001_dp, &
        10.8_dp, 11.6_dp, 12.8_dp, 13.8_dp, &
        14.6_dp, 15.8_dp, 16.8_dp, 17.6_dp],shape(x))
    call grey_erosion_nd(x,y,status,footprint=footprint,structure=structure, &
        axes=[3,1],origin=[0,-1],mode='nearest')
    call require(status==ndimage_status_success,'single-stage erosion origin')
    call require(maxval(abs(y-expected))<1.e-13_dp,'single-stage erosion values')
    expected=reshape([ &
        0.6_dp, 0.8_dp, 1.8_dp, 3.6_dp, &
        3.8_dp, 4.8_dp, 0.6_dp, 0.8_dp, &
        1.8_dp, 3.6_dp, 3.8_dp, 4.8_dp, &
        0.6_dp, 0.8_dp, 1.8_dp, 3.6_dp, &
        3.8_dp, 4.8_dp, 6.6_dp, 6.8_dp, &
        7.8_dp, 9.6_dp, 9.800000000000001_dp, 10.8_dp],shape(x))
    call grey_erosion_nd(x,y,status,footprint=footprint,structure=structure, &
        axes=[3,1],origin=[1,0],mode='nearest')
    call require(status==ndimage_status_success,'single-stage erosion origin')
    call require(maxval(abs(y-expected))<1.e-13_dp,'single-stage erosion values')
    expected=reshape([ &
        1.4_dp, 2.2_dp, 3.2_dp, 4.4_dp, &
        5.2_dp, 6.2_dp, 7.4_dp, 8.199999999999999_dp, &
        9.199999999999999_dp, 10.4_dp, 11.2_dp, 12.2_dp, &
        13.4_dp, 14.2_dp, 15.2_dp, 16.4_dp, &
        17.2_dp, 18.2_dp, 19.4_dp, 20.2_dp, &
        21.2_dp, 22.4_dp, 23.2_dp, 24.2_dp],shape(x))
    call grey_dilation_nd(x,y,status,footprint=footprint,structure=structure, &
        axes=[3,1],origin=[-2,0],mode='nearest')
    call require(status==ndimage_status_success,'single-stage dilation origin')
    call require(maxval(abs(y-expected))<1.e-13_dp,'single-stage dilation values')
    expected=reshape([ &
        13.4_dp, 14.2_dp, 15.2_dp, 16.4_dp, &
        17.2_dp, 18.2_dp, 19.4_dp, 20.2_dp, &
        21.2_dp, 22.4_dp, 23.2_dp, 24.2_dp, &
        19.4_dp, 20.2_dp, 21.2_dp, 22.4_dp, &
        23.2_dp, 24.2_dp, 19.4_dp, 20.2_dp, &
        21.2_dp, 22.4_dp, 23.2_dp, 24.2_dp],shape(x))
    call grey_dilation_nd(x,y,status,footprint=footprint,structure=structure, &
        axes=[3,1],origin=[0,0],mode='nearest')
    call require(status==ndimage_status_success,'single-stage dilation origin')
    call require(maxval(abs(y-expected))<1.e-13_dp,'single-stage dilation values')
    call grey_dilation_nd(x,y,status,footprint=footprint,structure=structure, &
        axes=[3,1],origin=[0,-1])
    call require(status==ndimage_status_invalid_input,'invalid single-stage origin')
    call grey_erosion_nd(x,y,status,footprint=footprint,structure=structure, &
        axes=[3,1],origin=[-2,0])
    call require(status==ndimage_status_invalid_input,'invalid single-stage origin')
    call grey_dilation_nd(x,y,status,footprint=footprint,structure=structure, &
        axes=[3,1],origin=[huge(0),0])
    call require(status==ndimage_status_invalid_input,'invalid single-stage origin')
    call grey_dilation_nd(x,y,status,footprint=footprint,structure=structure, &
        axes=[3,1],origin=[-huge(0)-1,0])
    call require(status==ndimage_status_invalid_input,'invalid single-stage origin')
    call grey_erosion_nd(x,y,status,footprint=footprint,structure=structure, &
        axes=[3,1],origin=[0,huge(0)])
    call require(status==ndimage_status_invalid_input,'invalid single-stage origin')
    print *, 'test_ndimage_gray_single_stage: PASS'
contains
    subroutine require(condition,message)
        logical, intent(in) :: condition !! assertion to verify
        character(len=*), intent(in) :: message !! failure description
        if (condition) return
        print *, 'FAIL: ',message
        error stop 1
    end subroutine require
end program test_ndimage_gray_single_stage
