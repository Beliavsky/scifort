! SPDX-License-Identifier: MIT
program test_interpolate_delaunay_2d_invalid
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
    use scifort_kinds, only: dp
    use scifort_interpolate_scattered, only: delaunay_2d, scattered_status_success, &
        scattered_status_invalid_input
    implicit none
    integer, allocatable :: simplices(:,:)
    real(dp) :: sites(3,2), bad(3,2)
    integer :: code

    sites(1,:) = [0.0_dp, 0.0_dp]
    sites(2,:) = [1.0_dp, 0.0_dp]
    sites(3,:) = [0.0_dp, 1.0_dp]
    call delaunay_2d(sites,simplices,code)
    if (code/=scattered_status_success) error stop 'valid planar triangle'
    if (any(shape(simplices)/=[3,1])) error stop 'planar triangle result shape'
    if (any(simplices<1) .or. any(simplices>3)) error stop 'planar triangle indices'

    call delaunay_2d(sites(:0,:),simplices,code)
    call invalid('empty sites')
    call delaunay_2d(sites(:2,:),simplices,code)
    call invalid('too few sites')
    call delaunay_2d(sites(:,:1),simplices,code)
    call invalid('missing coordinate')
    call delaunay_2d(reshape([reshape(sites,[6]),0.0_dp,0.0_dp,0.0_dp],[3,3]),simplices,code)
    call invalid('extra coordinate')
    bad=sites
    bad(2,1)=ieee_value(0.0_dp,ieee_quiet_nan)
    call delaunay_2d(bad,simplices,code)
    call invalid('NaN site')
    bad(2,1)=ieee_value(0.0_dp,ieee_positive_inf)
    call delaunay_2d(bad,simplices,code)
    call invalid('infinite site')
    print '(a)', 'test_interpolate_delaunay_2d_invalid: PASS'
contains
    subroutine invalid(label)
        character(len=*), intent(in) :: label !! rejected request being checked
        if (code/=scattered_status_invalid_input .or. allocated(simplices)) then
            print '(a)', 'FAIL: '//label
            error stop 1
        end if
    end subroutine invalid
end program test_interpolate_delaunay_2d_invalid
