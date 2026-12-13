! SPDX-License-Identifier: MIT
program test_interpolate_regular_grid_optional_nu
    use scifort_kinds, only: dp
    use scifort_interpolate_regular_grid, only: grid_axis, regular_grid_interpolator, &
        complex_regular_grid_interpolator, regular_grid_interpolator_type, &
        complex_regular_grid_interpolator_type
    implicit none
    type(grid_axis) :: axes(2)
    type(regular_grid_interpolator_type) :: grid, channels
    type(complex_regular_grid_interpolator_type) :: cgrid, cchannels
    real(dp) :: values(4,4), multichannel(4,4,2), query(2), queries(2,2), expected(2)
    real(dp), allocatable :: a(:), b(:,:), absent(:,:), present_orders(:,:)
    complex(dp), allocatable :: ca(:), cb(:,:)
    complex(dp) :: z
    real(dp) :: scalar
    integer :: i,j,status,zero(2)
    axes(1)=grid_axis([0.0_dp,1.0_dp,2.0_dp,3.0_dp])
    axes(2)=grid_axis([0.0_dp,1.0_dp,2.0_dp,3.0_dp])
    do j=1,4
        do i=1,4
            values(i,j)=1.0_dp+real(i-1,dp)+2.0_dp*real(j-1,dp)
        end do
    end do
    multichannel(:,:,1)=values
    multichannel(:,:,2)=2.0_dp*values
    grid=regular_grid_interpolator(axes,values,method='slinear',status=status)
    call check(status==0,'real construction')
    channels=regular_grid_interpolator(axes,multichannel,method='slinear',status=status)
    call check(status==0,'real multichannel construction')
    cgrid=complex_regular_grid_interpolator(axes,cmplx(values,0.5_dp*values,dp), &
        method='slinear',status=status)
    call check(status==0,'complex construction')
    cchannels=complex_regular_grid_interpolator(axes,cmplx(multichannel,0.5_dp*multichannel,dp), &
        method='slinear',status=status)
    call check(status==0,'complex multichannel construction')
    query=[0.5_dp,1.25_dp]
    queries(1,:)=query
    queries(2,:)=[1.2_dp,0.3_dp]
    expected=1.0_dp+queries(:,1)+2.0_dp*queries(:,2)
    zero=0

    scalar=grid%evaluate(query,status=status)
    call check(status==0.and.abs(scalar-expected(1))<1.0e-12_dp,'absent scalar orders')
    scalar=grid%evaluate(query,status=status,nu=zero)
    call check(status==0.and.abs(scalar-expected(1))<1.0e-12_dp,'present scalar orders')
    absent=grid%evaluate(queries,status=status)
    call check(status==0,'absent batch orders')
    present_orders=grid%evaluate(queries,status=status,nu=zero)
    call check(status==0.and.maxval(abs(absent-present_orders))<1.0e-12_dp,'batch agreement')
    a=grid%evaluate_values(queries,status=status)
    call check(status==0.and.maxval(abs(a-expected))<1.0e-12_dp,'absent scalar batch orders')
    a=grid%evaluate_values(queries,status=status,nu=zero)
    call check(status==0.and.maxval(abs(a-expected))<1.0e-12_dp,'present scalar batch orders')
    a=channels%evaluate_channels(query,status=status)
    call check(status==0.and.maxval(abs(a-[expected(1),2*expected(1)]))<1.0e-12_dp, &
        'absent channel orders')
    a=channels%evaluate_channels(query,status=status,nu=zero)
    call check(status==0.and.maxval(abs(a-[expected(1),2*expected(1)]))<1.0e-12_dp, &
        'present channel orders')
    b=channels%evaluate(queries,status=status,nu=[1,0])
    call check(status==0.and.maxval(abs(b(:,1)-1.0_dp))<1.0e-12_dp,'real derivative orders')

    z=cgrid%evaluate(query,status=status)
    call check(status==0.and.abs(z-cmplx(expected(1),0.5_dp*expected(1),dp))<1.0e-12_dp, &
        'absent complex scalar orders')
    z=cgrid%evaluate(query,status=status,nu=zero)
    call check(status==0.and.abs(z-cmplx(expected(1),0.5_dp*expected(1),dp))<1.0e-12_dp, &
        'present complex scalar orders')
    cb=cgrid%evaluate(queries,status=status)
    call check(status==0.and.maxval(abs(cb(:,1)-cmplx(expected,0.5_dp*expected,dp)))<1.0e-12_dp, &
        'absent complex batch orders')
    cb=cgrid%evaluate(queries,status=status,nu=zero)
    call check(status==0.and.maxval(abs(cb(:,1)-cmplx(expected,0.5_dp*expected,dp)))<1.0e-12_dp, &
        'present complex batch orders')
    ca=cgrid%evaluate_values(queries,status=status)
    call check(status==0.and.maxval(abs(ca-cmplx(expected,0.5_dp*expected,dp)))<1.0e-12_dp, &
        'absent complex scalar batch orders')
    ca=cgrid%evaluate_values(queries,status=status,nu=zero)
    call check(status==0.and.maxval(abs(ca-cmplx(expected,0.5_dp*expected,dp)))<1.0e-12_dp, &
        'present complex scalar batch orders')
    ca=cchannels%evaluate_channels(query,status=status)
    call check(status==0.and.size(ca)==2,'absent complex channel orders')
    ca=cchannels%evaluate_channels(query,status=status,nu=zero)
    call check(status==0.and.size(ca)==2,'present complex channel orders')
    cb=cchannels%evaluate(queries,status=status,nu=[1,0])
    call check(status==0.and.maxval(abs(cb(:,1)-cmplx(1.0_dp,0.5_dp,dp)))<1.0e-12_dp, &
        'complex derivative orders')
    scalar=grid%evaluate(query,method='cubic',status=status)
    call check(status==0.and.abs(scalar-expected(1))<1.0e-12_dp,'absent override orders')
    b=grid%evaluate(queries,method='cubic',status=status,nu=zero)
    call check(status==0.and.maxval(abs(b(:,1)-expected))<1.0e-12_dp,'present override orders')
    b=grid%evaluate(queries,method='cubic',status=status)
    call check(status==0.and.maxval(abs(b(:,1)-expected))<1.0e-12_dp,'absent batch override orders')
    scalar=grid%evaluate(query,status=status,nu=[0])
    call check(status==1,'invalid derivative shape')
    print '(a)', 'test_interpolate_regular_grid_optional_nu: PASS'
contains
    subroutine check(condition,label)
        logical, intent(in) :: condition !! assertion under test
        character(len=*), intent(in) :: label !! behavior being verified
        if (.not.condition) then
            print '(a)', 'FAIL: '//label
            error stop 1
        end if
    end subroutine check
end program test_interpolate_regular_grid_optional_nu
