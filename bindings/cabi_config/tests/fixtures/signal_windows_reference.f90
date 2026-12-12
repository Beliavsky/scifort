! SPDX-License-Identifier: MIT
program signal_windows_reference
    use scifort_kinds, only: dp
    use scifort_signal_windows_extra, only: window_samples, general_cosine, chebwin, &
        taylor, kaiser_bessel_derived
    use scifort_signal_spectral, only: get_window, spectral_named_window
    use scifort_signal_dpss, only: dpss, dpss_result
    implicit none
    real(dp), allocatable :: values(:)
    type(dpss_result) :: result
    integer :: status
    values=window_samples('hann',8,status=status)
    call emit('window_samples',values,status)
    values=general_cosine(8,[0.5_dp,0.5_dp],status=status)
    call emit('general_cosine',values,status)
    values=chebwin(8,80.0_dp,status=status)
    call emit('chebwin',values,status)
    values=taylor(8,status=status)
    call emit('taylor',values,status)
    values=kaiser_bessel_derived(8,6.0_dp,status=status)
    call emit('kaiser_bessel_derived',values,status)
    values=get_window('hann',8,status=status)
    call emit('get_window',values,status)
    values=spectral_named_window('hann',8,status)
    call emit('spectral_named_window',values,status)
    result=dpss(8,2.0_dp)
    call emit('dpss_native_default',[reshape(result%tapers,[size(result%tapers)]), &
        result%ratios],result%status)
    result=dpss(8,2.0_dp,norm='l2')
    call emit('dpss',[reshape(result%tapers,[size(result%tapers)]),result%ratios],result%status)
contains
    subroutine emit(name,values,status)
        character(*), intent(in) :: name !! native method label
        real(dp), intent(in) :: values(:) !! unrestricted native output sequence
        integer, intent(in) :: status !! native success code
        if (status/=0) error stop 'native window reference failed'
        write(*,'(a,1x,*(es26.17e3,1x))') name,values
    end subroutine emit
end program signal_windows_reference
