! SPDX-License-Identifier: MIT
program test_signal_fftconvolve_optional_axes
    use scifort_kinds, only: dp
    use scifort_signal_fftconvolve, only: fftconvolve
    use scifort_signal_convolve_nd, only: convolve_nd, correlate_nd, convolution_shape_nd
    implicit none
    real(dp) :: a(3) = [1.0_dp,-2.0_dp,0.5_dp], b(2) = [0.25_dp,2.0_dp]
    complex(dp) :: z(3), h(2)
    real(dp), allocatable :: r1(:), r2(:,:), r3(:,:,:)
    complex(dp), allocatable :: c1(:), c2(:,:), c3(:,:,:), expected(:)
    character(5), parameter :: modes(3) = ['full ', 'same ', 'valid']
    integer :: k, first_status, second_status
    integer, allocatable :: dimensions(:)

    z = cmplx(a,0.3_dp*a,dp)
    h = cmplx(b,0.7_dp*b,dp)
    do k = 1,3
        r1 = fftconvolve(a,b,trim(modes(k)),axes=[1],status=first_status)
        expected = cmplx(r1,0.0_dp,dp)
        r1 = fftconvolve(a,b,trim(modes(k)),status=second_status)
        call check(cmplx(r1,0.0_dp,dp),expected,first_status,second_status)
        c1 = fftconvolve(z,h,trim(modes(k)),axes=[1],status=first_status)
        expected = c1
        c1 = fftconvolve(z,h,trim(modes(k)),status=second_status)
        call check(c1,expected,first_status,second_status)
        c1 = fftconvolve(a,h,trim(modes(k)),axes=[1],status=first_status)
        expected = c1
        c1 = fftconvolve(a,h,trim(modes(k)),status=second_status)
        call check(c1,expected,first_status,second_status)
        c1 = fftconvolve(z,b,trim(modes(k)),axes=[1],status=first_status)
        expected = c1
        c1 = fftconvolve(z,b,trim(modes(k)),status=second_status)
        call check(c1,expected,first_status,second_status)

        r2 = fftconvolve(reshape(a,[3,1]),reshape(b,[2,1]),trim(modes(k)), &
            axes=[1,2],status=first_status)
        expected = cmplx(reshape(r2,[size(r2)]),0.0_dp,dp)
        r2 = fftconvolve(reshape(a,[3,1]),reshape(b,[2,1]),trim(modes(k)),status=second_status)
        call check(cmplx(reshape(r2,[size(r2)]),0.0_dp,dp),expected,first_status,second_status)
        c2 = fftconvolve(reshape(z,[3,1]),reshape(h,[2,1]),trim(modes(k)), &
            axes=[1,2],status=first_status)
        expected = reshape(c2,[size(c2)])
        c2 = fftconvolve(reshape(z,[3,1]),reshape(h,[2,1]),trim(modes(k)),status=second_status)
        call check(reshape(c2,[size(c2)]),expected,first_status,second_status)
        c2 = fftconvolve(reshape(a,[3,1]),reshape(h,[2,1]),trim(modes(k)), &
            axes=[1,2],status=first_status)
        expected = reshape(c2,[size(c2)])
        c2 = fftconvolve(reshape(a,[3,1]),reshape(h,[2,1]),trim(modes(k)),status=second_status)
        call check(reshape(c2,[size(c2)]),expected,first_status,second_status)
        c2 = fftconvolve(reshape(z,[3,1]),reshape(b,[2,1]),trim(modes(k)), &
            axes=[1,2],status=first_status)
        expected = reshape(c2,[size(c2)])
        c2 = fftconvolve(reshape(z,[3,1]),reshape(b,[2,1]),trim(modes(k)),status=second_status)
        call check(reshape(c2,[size(c2)]),expected,first_status,second_status)

        r3 = fftconvolve(reshape(a,[3,1,1]),reshape(b,[2,1,1]),trim(modes(k)), &
            axes=[1,2,3],status=first_status)
        expected = cmplx(reshape(r3,[size(r3)]),0.0_dp,dp)
        r3 = fftconvolve(reshape(a,[3,1,1]),reshape(b,[2,1,1]),trim(modes(k)),status=second_status)
        call check(cmplx(reshape(r3,[size(r3)]),0.0_dp,dp),expected,first_status,second_status)
        c3 = fftconvolve(reshape(z,[3,1,1]),reshape(h,[2,1,1]),trim(modes(k)), &
            axes=[1,2,3],status=first_status)
        expected = reshape(c3,[size(c3)])
        c3 = fftconvolve(reshape(z,[3,1,1]),reshape(h,[2,1,1]),trim(modes(k)),status=second_status)
        call check(reshape(c3,[size(c3)]),expected,first_status,second_status)
        expected = fftconvolve(a,h,trim(modes(k)),axes=[1],status=first_status)
        c1 = 0.0_dp*expected
        call convolve_nd(a,h,c1,trim(modes(k)),method='direct',status=second_status)
        call check(c1,expected,first_status,second_status)
        expected = fftconvolve(a,conjg(h(2:1:-1)),trim(modes(k)), &
            axes=[1],status=first_status)
        c1 = 0.0_dp*expected
        call correlate_nd(a,h,c1,trim(modes(k)),method='direct',status=second_status)
        call check(c1,expected,first_status,second_status)
        c3 = fftconvolve(reshape(a,[3,1,1]),reshape(h,[2,1,1]),trim(modes(k)), &
            axes=[1,2,3],status=first_status)
        expected = reshape(c3,[size(c3)])
        c3 = fftconvolve(reshape(a,[3,1,1]),reshape(h,[2,1,1]),trim(modes(k)),status=second_status)
        call check(reshape(c3,[size(c3)]),expected,first_status,second_status)
        c3 = fftconvolve(reshape(z,[3,1,1]),reshape(b,[2,1,1]),trim(modes(k)), &
            axes=[1,2,3],status=first_status)
        expected = reshape(c3,[size(c3)])
        c3 = fftconvolve(reshape(z,[3,1,1]),reshape(b,[2,1,1]),trim(modes(k)),status=second_status)
        call check(reshape(c3,[size(c3)]),expected,first_status,second_status)
    end do
    c1 = fftconvolve(a,h,status=first_status)
    expected = fftconvolve(a,h,axes=[1],status=second_status)
    call check(c1,expected,first_status,second_status)
    dimensions = convolution_shape_nd([huge(0)],[1],status=first_status)
    if (first_status/=0) error stop 'maximum first extent status'
    if (size(dimensions)/=1) error stop 'maximum first extent rank'
    if (dimensions(1)/=huge(0)) error stop 'maximum first extent value'
    dimensions = convolution_shape_nd([1],[huge(0)],status=first_status)
    if (first_status/=0) error stop 'maximum second extent status'
    if (size(dimensions)/=1) error stop 'maximum second extent rank'
    if (dimensions(1)/=huge(0)) error stop 'maximum second extent value'
    dimensions = convolution_shape_nd([huge(0)],[2],status=first_status)
    if (first_status/=1 .or. size(dimensions)/=0) error stop 'overflowing output extent'
    print '(a)', 'test_signal_fftconvolve_optional_axes: PASS'
contains
    subroutine check(actual,reference,first,second)
        !! n=size(reference) >= 1; both vectors have n entries.
        complex(dp), intent(in) :: actual(:) !! shape (n); result with omitted axes
        complex(dp), intent(in) :: reference(:) !! shape (n); explicit all-axis result
        integer, intent(in) :: first !! explicit-axis completion status
        integer, intent(in) :: second !! omitted-axis completion status
        if (first/=0 .or. second/=0) error stop 'FFT convolution status'
        if (size(actual)/=size(reference)) error stop 'FFT convolution shape'
        if (any(abs(actual-reference)>4.0e-12_dp)) error stop 'FFT convolution axes presence'
    end subroutine check
end program test_signal_fftconvolve_optional_axes
