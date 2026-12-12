! SPDX-License-Identifier: MIT
! Direct native reference calls, independent of generated forwarding modules.
program signal_spectral_reference
    use scifort_kinds, only : dp
    use scifort_signal_spectral, only : spectral_result, cross_spectral_result, &
        stft_result, spectrogram_result, periodogram, welch, csd, coherence, stft, spectrogram
    use scifort_signal_spectral_complex, only : periodogram_complex, welch_complex, &
        csd_complex, coherence_complex, stft_complex, spectrogram_complex, &
        csd_real_complex, csd_complex_real, coherence_real_complex, coherence_complex_real
    implicit none
    real(dp) :: x(8), y(8)
    complex(dp) :: z(8), w(8)
    integer :: i
    type(spectral_result) :: r
    type(cross_spectral_result) :: c
    type(stft_result) :: s
    type(spectrogram_result) :: g
    x = [(real(i,dp),i=1,8)]
    y = x/2.0_dp
    z = cmplx(x,y,dp)
    w = cmplx(y,-x,dp)
    r = periodogram(x)
    if (r%status /= 0) stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "periodogram", &
        r%frequencies, r%power
    r = welch(x)
    if (r%status /= 0) stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "welch", &
        r%frequencies, r%power
    c = csd(x, y)
    if (c%status /= 0) stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "csd", &
        c%frequencies, real(c%power,dp), aimag(c%power)
    r = coherence(x, y)
    if (r%status /= 0) stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "coherence", &
        r%frequencies, r%power
    s = stft(x)
    if (s%status /= 0) stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "stft", &
        s%frequencies, s%times, real(s%values,dp), aimag(s%values)
    g = spectrogram(x)
    if (g%status /= 0) stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "spectrogram", &
        g%frequencies, g%times, g%power
    r = periodogram_complex(z)
    if (r%status /= 0) stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "periodogram_complex", &
        r%frequencies, r%power
    r = welch_complex(z)
    if (r%status /= 0) stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "welch_complex", &
        r%frequencies, r%power
    c = csd_complex(z, w)
    if (c%status /= 0) stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "csd_complex", &
        c%frequencies, real(c%power,dp), aimag(c%power)
    r = coherence_complex(z, w)
    if (r%status /= 0) stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "coherence_complex", &
        r%frequencies, r%power
    s = stft_complex(z)
    if (s%status /= 0) stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "stft_complex", &
        s%frequencies, s%times, real(s%values,dp), aimag(s%values)
    g = spectrogram_complex(z)
    if (g%status /= 0) stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "spectrogram_complex", &
        g%frequencies, g%times, g%power
    c = csd_real_complex(x, w)
    if (c%status /= 0) stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "csd_real_complex", &
        c%frequencies, real(c%power,dp), aimag(c%power)
    c = csd_complex_real(z, y)
    if (c%status /= 0) stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "csd_complex_real", &
        c%frequencies, real(c%power,dp), aimag(c%power)
    r = coherence_real_complex(x, w)
    if (r%status /= 0) stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "coherence_real_complex", &
        r%frequencies, r%power
    r = coherence_complex_real(z, y)
    if (r%status /= 0) stop 1
    write(*,'(a,1x,*(es25.16e3,1x))') "coherence_complex_real", &
        r%frequencies, r%power
end program signal_spectral_reference
