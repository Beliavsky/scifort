! SPDX-License-Identifier: MIT
program test_signal_hilbert_empty
    use scifort_kinds, only: dp
    use scifort_signal_hilbert_nd, only: hilbert_into
    implicit none
    real(dp), allocatable :: x(:,:,:)
    complex(dp), allocatable :: y(:,:,:)
    real(dp) :: empty(0)
    complex(dp) :: padded(7)
    integer :: code

    ! A zero batch extent permits large leading extents without allocating data.
    allocate(x(2**30,3,0),y(2**30,3,0))
    call hilbert_into(x,y,axis=2,status=code)
    if (code/=0) error stop 'empty Hilbert batch'
    if (size(y)/=0) error stop 'empty Hilbert result extent'

    ! An explicitly positive FFT length can pad an empty signal with zeros.
    padded=cmplx(37.0_dp,-11.0_dp,dp)
    call hilbert_into(empty,padded,n=7,status=code)
    if (code/=0) error stop 'empty signal padding'
    if (any(abs(padded)>1.0e-14_dp)) error stop 'padded zero analytic signal'
    print '(a)', 'test_signal_hilbert_empty: PASS'
end program test_signal_hilbert_empty
