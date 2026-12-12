! SPDX-License-Identifier: MIT
! Direct original native calls; no generated bridge or C adapter is imported.
program signal_nd_inverse_reference
    use scifort_kinds, only : dp
    use scifort_signal_spectral_nd, only : periodogram_into, welch_into, csd_into, coherence_into
    use scifort_signal_timefreq_nd, only : stft_into, spectrogram_into
    use scifort_signal_istft, only : istft, check_cola, check_nola
    use scifort_signal_istft_nd, only : istft_into
    implicit none
    real(dp) :: x(2,8), y(2,8), weights(8)
    complex(dp) :: z(2,8), w(2,8)
    real(dp), allocatable :: r2(:,:), r3(:,:,:), f(:), t(:), sample_r(:)
    complex(dp), allocatable :: c2(:,:), c3(:,:,:), input2(:,:), input3(:,:,:), sample_c(:)
    integer :: i, status
    logical :: valid
    x=reshape([(real(i,dp),i=1,16)],[2,8])/10.0_dp
    y=x/2.0_dp
    z=cmplx(x,y,dp)
    w=cmplx(y,-x,dp)
    weights=1.0_dp
    if (allocated(r2)) deallocate(r2)
    allocate(r2(2,3))
    call periodogram_into( &
        x=x, &
        result=r2, &
        frequencies=f, &
        status=status, &
        window='hann', &
        detrend='constant', &
        axis=2, &
        nfft=4)
    if (status /= 0) error stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_real.periodogram_real.frequencies", &
        f
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_real.periodogram_real.result", &
        r2
    if (allocated(r2)) deallocate(r2)
    allocate(r2(2,3))
    call welch_into( &
        x=x, &
        result=r2, &
        frequencies=f, &
        status=status, &
        window='hann', &
        detrend='constant', &
        axis=2, &
        nfft=4, &
        nperseg=4, &
        noverlap=2)
    if (status /= 0) error stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_real.welch_real.frequencies", &
        f
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_real.welch_real.result", &
        r2
    if (allocated(c2)) deallocate(c2)
    allocate(c2(2,3))
    call csd_into( &
        x=x, &
        y=y, &
        result=c2, &
        frequencies=f, &
        status=status, &
        window='hann', &
        detrend='constant', &
        axis=2, &
        nfft=4, &
        nperseg=4, &
        noverlap=2)
    if (status /= 0) error stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_real.csd_rr.frequencies", &
        f
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_real.csd_rr.result.real", &
        real(c2,dp)
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_real.csd_rr.result.imag", &
        aimag(c2)
    if (allocated(r2)) deallocate(r2)
    allocate(r2(2,3))
    call coherence_into( &
        x=x, &
        y=y, &
        result=r2, &
        frequencies=f, &
        status=status, &
        window='hann', &
        detrend='constant', &
        axis=2, &
        nfft=4, &
        nperseg=4, &
        noverlap=2)
    if (status /= 0) error stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_real.coherence_rr.frequencies", &
        f
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_real.coherence_rr.result", &
        r2
    if (allocated(r2)) deallocate(r2)
    allocate(r2(2,4))
    call periodogram_into( &
        x=z, &
        result=r2, &
        frequencies=f, &
        status=status, &
        window='hann', &
        detrend='constant', &
        axis=2, &
        nfft=4)
    if (status /= 0) error stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_complex.periodogram_complex.frequencies", &
        f
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_complex.periodogram_complex.result", &
        r2
    if (allocated(r2)) deallocate(r2)
    allocate(r2(2,4))
    call welch_into( &
        x=z, &
        result=r2, &
        frequencies=f, &
        status=status, &
        window='hann', &
        detrend='constant', &
        axis=2, &
        nfft=4, &
        nperseg=4, &
        noverlap=2)
    if (status /= 0) error stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_complex.welch_complex.frequencies", &
        f
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_complex.welch_complex.result", &
        r2
    if (allocated(c2)) deallocate(c2)
    allocate(c2(2,4))
    call csd_into( &
        x=z, &
        y=w, &
        result=c2, &
        frequencies=f, &
        status=status, &
        window='hann', &
        detrend='constant', &
        axis=2, &
        nfft=4, &
        nperseg=4, &
        noverlap=2)
    if (status /= 0) error stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_complex.csd_cc.frequencies", &
        f
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_complex.csd_cc.result.real", &
        real(c2,dp)
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_complex.csd_cc.result.imag", &
        aimag(c2)
    if (allocated(c2)) deallocate(c2)
    allocate(c2(2,4))
    call csd_into( &
        x=x, &
        y=w, &
        result=c2, &
        frequencies=f, &
        status=status, &
        window='hann', &
        detrend='constant', &
        axis=2, &
        nfft=4, &
        nperseg=4, &
        noverlap=2)
    if (status /= 0) error stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_complex.csd_rc.frequencies", &
        f
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_complex.csd_rc.result.real", &
        real(c2,dp)
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_complex.csd_rc.result.imag", &
        aimag(c2)
    if (allocated(c2)) deallocate(c2)
    allocate(c2(2,4))
    call csd_into( &
        x=z, &
        y=y, &
        result=c2, &
        frequencies=f, &
        status=status, &
        window='hann', &
        detrend='constant', &
        axis=2, &
        nfft=4, &
        nperseg=4, &
        noverlap=2)
    if (status /= 0) error stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_complex.csd_cr.frequencies", &
        f
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_complex.csd_cr.result.real", &
        real(c2,dp)
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_complex.csd_cr.result.imag", &
        aimag(c2)
    if (allocated(r2)) deallocate(r2)
    allocate(r2(2,4))
    call coherence_into( &
        x=z, &
        y=w, &
        result=r2, &
        frequencies=f, &
        status=status, &
        window='hann', &
        detrend='constant', &
        axis=2, &
        nfft=4, &
        nperseg=4, &
        noverlap=2)
    if (status /= 0) error stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_complex.coherence_cc.frequencies", &
        f
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_complex.coherence_cc.result", &
        r2
    if (allocated(r2)) deallocate(r2)
    allocate(r2(2,4))
    call coherence_into( &
        x=x, &
        y=w, &
        result=r2, &
        frequencies=f, &
        status=status, &
        window='hann', &
        detrend='constant', &
        axis=2, &
        nfft=4, &
        nperseg=4, &
        noverlap=2)
    if (status /= 0) error stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_complex.coherence_rc.frequencies", &
        f
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_complex.coherence_rc.result", &
        r2
    if (allocated(r2)) deallocate(r2)
    allocate(r2(2,4))
    call coherence_into( &
        x=z, &
        y=y, &
        result=r2, &
        frequencies=f, &
        status=status, &
        window='hann', &
        detrend='constant', &
        axis=2, &
        nfft=4, &
        nperseg=4, &
        noverlap=2)
    if (status /= 0) error stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_complex.coherence_cr.frequencies", &
        f
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_spectral_nd_complex.coherence_cr.result", &
        r2
    if (allocated(c3)) deallocate(c3)
    allocate(c3(2,3,5))
    call stft_into( &
        x=x, &
        result=c3, &
        frequencies=f, &
        status=status, &
        window='hann', &
        detrend='constant', &
        axis=2, &
        nfft=4, &
        nperseg=4, &
        noverlap=2, &
        times=t)
    if (status /= 0) error stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_timefreq_nd.stft_real.frequencies", &
        f
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_timefreq_nd.stft_real.times", &
        t
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_timefreq_nd.stft_real.result.real", &
        real(c3,dp)
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_timefreq_nd.stft_real.result.imag", &
        aimag(c3)
    if (allocated(c3)) deallocate(c3)
    allocate(c3(2,4,5))
    call stft_into( &
        x=z, &
        result=c3, &
        frequencies=f, &
        status=status, &
        window='hann', &
        detrend='constant', &
        axis=2, &
        nfft=4, &
        nperseg=4, &
        noverlap=2, &
        times=t)
    if (status /= 0) error stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_timefreq_nd.stft_complex.frequencies", &
        f
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_timefreq_nd.stft_complex.times", &
        t
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_timefreq_nd.stft_complex.result.real", &
        real(c3,dp)
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_timefreq_nd.stft_complex.result.imag", &
        aimag(c3)
    if (allocated(r3)) deallocate(r3)
    allocate(r3(2,3,3))
    call spectrogram_into( &
        x=x, &
        result=r3, &
        frequencies=f, &
        status=status, &
        window='hann', &
        detrend='constant', &
        axis=2, &
        nfft=4, &
        nperseg=4, &
        noverlap=2, &
        times=t)
    if (status /= 0) error stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_timefreq_nd.spectrogram_rr.frequencies", &
        f
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_timefreq_nd.spectrogram_rr.times", &
        t
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_timefreq_nd.spectrogram_rr.result", &
        r3
    if (allocated(r3)) deallocate(r3)
    allocate(r3(2,4,3))
    call spectrogram_into( &
        x=z, &
        result=r3, &
        frequencies=f, &
        status=status, &
        window='hann', &
        detrend='constant', &
        axis=2, &
        nfft=4, &
        nperseg=4, &
        noverlap=2, &
        times=t)
    if (status /= 0) error stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_timefreq_nd.spectrogram_cr.frequencies", &
        f
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_timefreq_nd.spectrogram_cr.times", &
        t
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_timefreq_nd.spectrogram_cr.result", &
        r3
    if (allocated(c3)) deallocate(c3)
    allocate(c3(2,3,3))
    call spectrogram_into( &
        x=x, &
        result=c3, &
        frequencies=f, &
        status=status, &
        window='hann', &
        detrend='constant', &
        axis=2, &
        nfft=4, &
        nperseg=4, &
        noverlap=2, &
        times=t, &
        mode='complex')
    if (status /= 0) error stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_timefreq_nd.spectrogram_rc.frequencies", &
        f
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_timefreq_nd.spectrogram_rc.times", &
        t
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_timefreq_nd.spectrogram_rc.result.real", &
        real(c3,dp)
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_timefreq_nd.spectrogram_rc.result.imag", &
        aimag(c3)
    if (allocated(c3)) deallocate(c3)
    allocate(c3(2,4,3))
    call spectrogram_into( &
        x=z, &
        result=c3, &
        frequencies=f, &
        status=status, &
        window='hann', &
        detrend='constant', &
        axis=2, &
        nfft=4, &
        nperseg=4, &
        noverlap=2, &
        times=t, &
        mode='complex')
    if (status /= 0) error stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_timefreq_nd.spectrogram_cc.frequencies", &
        f
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_timefreq_nd.spectrogram_cc.times", &
        t
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_timefreq_nd.spectrogram_cc.result.real", &
        real(c3,dp)
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_timefreq_nd.spectrogram_cc.result.imag", &
        aimag(c3)
    if (allocated(input2)) deallocate(input2)
    allocate(input2(3,3))
    input2=(1.0_dp,0.0_dp)
    call istft(input2,sample_r,times=t,status=status)
    if (status /= 0) error stop 3
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_inverse_stft.istft_real.times", &
        t
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_inverse_stft.istft_real.samples", &
        sample_r
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_inverse_stft.istft_real.native_status", &
        real(status,dp)
    if (allocated(input2)) deallocate(input2)
    allocate(input2(4,3))
    input2=(1.0_dp,0.0_dp)
    call istft(input2,sample_c,times=t,status=status)
    if (status /= 0) error stop 3
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_inverse_stft.istft_complex.times", &
        t
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_inverse_stft.istft_complex.samples.real", &
        real(sample_c,dp)
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_inverse_stft.istft_complex.samples.imag", &
        aimag(sample_c)
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_inverse_stft.istft_complex.native_status", &
        real(status,dp)
    valid=check_cola('hann',8,4,status=status)
    if (status /= 0) error stop 2
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_overlap_checks.check_cola_named.valid", &
        real(merge(1,0,valid),dp)
    valid=check_cola(weights,8,4,status=status)
    if (status /= 0) error stop 2
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_overlap_checks.check_cola_values.valid", &
        real(merge(1,0,valid),dp)
    valid=check_nola('hann',8,4,status=status)
    if (status /= 0) error stop 2
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_overlap_checks.check_nola_named.valid", &
        real(merge(1,0,valid),dp)
    valid=check_nola(weights,8,4,status=status)
    if (status /= 0) error stop 2
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_overlap_checks.check_nola_values.valid", &
        real(merge(1,0,valid),dp)
    if (allocated(input3)) deallocate(input3)
    allocate(input3(2,3,3))
    input3=(1.0_dp,0.0_dp)
    if (allocated(r2)) deallocate(r2)
    allocate(r2(2,4))
    call istft_into(input3,r2,times=t,status=status)
    if (status /= 0) error stop 3
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_inverse_stft_nd.istft_into_real.times", &
        t
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_inverse_stft_nd.istft_into_real.result", &
        r2
    if (allocated(input3)) deallocate(input3)
    allocate(input3(2,4,3))
    input3=(1.0_dp,0.0_dp)
    if (allocated(c2)) deallocate(c2)
    allocate(c2(2,4))
    call istft_into(input3,c2,times=t,status=status)
    if (status /= 0) error stop 3
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_inverse_stft_nd.istft_into_complex.times", &
        t
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_inverse_stft_nd.istft_into_complex.result.real", &
        real(c2,dp)
    write(*,'(a,1x,*(es25.16e3,1x))') "signal_inverse_stft_nd.istft_into_complex.result.imag", &
        aimag(c2)
end program signal_nd_inverse_reference
