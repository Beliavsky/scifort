! SPDX-License-Identifier: MIT
program test_signal_coherence_grids
    use scifort_kinds, only: dp
    use scifort_signal_spectral, only: coherence, spectral_result, &
        spectral_status_success, spectral_status_invalid_input
    use scifort_signal_spectral_complex, only: coherence_complex, coherence_real_complex
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    real(dp) :: x(17), y(17)
    complex(dp) :: z(17)
    type(spectral_result) :: result
    integer :: i

    do i=1,17
        x(i)=sin(0.31_dp*real(i,dp))+0.05_dp*real(i,dp)
        y(i)=cos(0.17_dp*real(i,dp))+0.03_dp*real(i,dp)
    end do
    z=cmplx(y,0.2_dp*x,dp)
    result=coherence(x(:14),y)
    call invalid(result,'unequal grid lengths')
    result=coherence(x(:16),y)
    call invalid(result,'equal bin counts with unequal grid spacing')
    result=coherence_complex(cmplx(x(:16),0.0_dp,dp),z)
    call invalid(result,'complex grid lengths')
    result=coherence_real_complex(x(:16),z)
    call invalid(result,'mixed grid lengths')
    result=coherence(x(:16),y,nperseg=8)
    if (result%status/=spectral_status_success .or. size(result%power)/=5) &
        error stop 'compatible real grid rejected'
    if (.not.all(ieee_is_finite(result%power))) error stop 'compatible real grid nonfinite'
    result=coherence_complex(cmplx(x(:16),0.0_dp,dp),z,nperseg=8)
    if (result%status/=spectral_status_success .or. size(result%power)/=8) &
        error stop 'compatible complex grid rejected'
    if (.not.all(ieee_is_finite(result%power))) error stop 'compatible complex grid nonfinite'
    print '(a)', 'test_signal_coherence_grids passed'
contains
    subroutine invalid(result,label)
        type(spectral_result), intent(in) :: result !! returned status and result buffers
        character(*), intent(in) :: label !! failed-call description
        if (result%status/=spectral_status_invalid_input) then
            print '(a)', label
            error stop 'incompatible grids accepted'
        end if
        if (size(result%frequencies)/=0 .or. size(result%power)/=0) &
            error stop 'incompatible grids published partial results'
    end subroutine invalid
end program test_signal_coherence_grids
