! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_signal_zpk_design
    !! IIR design composed from existing native root-domain operations.
    !! Retain repeated roots directly instead of recovering them from expanded BA data.
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_signal_analog_sos, only : analog_zpk_result, analog_design => iirfilter_zpk
    use scifort_signal_analog_prototypes, only : analog_prototype_result, besselap
    use scifort_signal_frequency_transforms, only : analog_zpk_transform_result, &
        lp2lp_zpk, lp2hp_zpk, lp2bp_zpk, lp2bs_zpk
    use scifort_signal_bilinear, only : bilinear_zpk
    implicit none
    private
    public :: iirfilter_zpk
contains
    recursive function iirfilter_zpk(order, cutoff, btype, ftype, rp, rs, fs, analog, &
            norm) result(out)
        !! Design a digital or analog IIR filter without polynomial expansion.
        !! nedge = size(cutoff); one edge for low/highpass, two increasing edges for bands.
        !! Frequencies use fs units for digital design or rad/s for analog design.
        !! This SciFort extension composes existing prototype, frequency and bilinear maps.
        !! Return the existing analog_zpk_result record; analog selects its complex plane.
        integer, intent(in) :: order !! prototype order, 1 through 20
        real(dp), intent(in) :: cutoff(:) !! shape (nedge); positive critical frequencies
        character(*), intent(in), optional :: btype !! lowpass default, highpass, bandpass or bandstop
        character(*), intent(in), optional :: ftype !! butter default, cheby1, cheby2, ellip or bessel
        real(dp), intent(in), optional :: rp !! required positive passband ripple for cheby1/ellip, dB
        real(dp), intent(in), optional :: rs !! required positive stop loss for cheby2/ellip, dB
        real(dp), intent(in), optional :: fs !! positive digital sample rate, default 2; omit for analog
        logical, intent(in), optional :: analog !! true for analog design, default false
        character(*), intent(in), optional :: norm !! Bessel-only phase default, delay or mag
        type(analog_zpk_result) :: out
        type(analog_zpk_result) :: prototype
        type(analog_prototype_result) :: bessel_prototype
        type(analog_zpk_transform_result) :: mapped, digital
        real(dp) :: omega(size(cutoff)), rate, twice_rate, center, bandwidth
        real(dp) :: left_root, right_root, center_limit
        real(dp), parameter :: pi = acos(-1.0_dp)
        character(:), allocatable :: mode, family
        logical :: is_analog

        if (order < 1 .or. order > 20) return
        if (size(cutoff) < 1 .or. size(cutoff) > 2) return
        if (.not. all(ieee_is_finite(cutoff))) return
        if (any(cutoff <= 0.0_dp)) return
        mode = 'lowpass'
        family = 'butter'
        is_analog = .false.
        if (present(btype)) mode = trim(btype)
        if (present(ftype)) family = trim(ftype)
        if (present(analog)) is_analog = analog
        select case (mode)
        case ('low', 'lowpass', 'high', 'highpass')
            if (size(cutoff) /= 1) return
        case ('band', 'bandpass', 'stop', 'bandstop')
            if (size(cutoff) /= 2) return
            if (cutoff(1) >= cutoff(2)) return
        case default
            return
        end select
        if (present(norm)) then
            if (family /= 'bessel') return
        end if
        omega = cutoff
        rate = 2.0_dp
        if (is_analog) then
            if (present(fs)) return
        else
            if (present(fs)) rate = fs
            if (.not. ieee_is_finite(rate)) return
            if (rate <= 0.0_dp .or. rate >= huge(rate)/4.0_dp) return
            if (any(cutoff >= rate/2.0_dp)) return
            twice_rate = 2.0_dp*rate
            omega = tan(pi*(cutoff/rate))
            if (any(omega > huge(rate)/max(1.0_dp,twice_rate))) return
            omega = twice_rate*omega
            if (.not. all(ieee_is_finite(omega))) return
            if (any(omega <= 0.0_dp)) return
        end if

        if (family == 'bessel') then
            if (present(rp) .or. present(rs)) return
            bessel_prototype = besselap(order, norm)
            if (bessel_prototype%status /= 0) return
            prototype%zeros = bessel_prototype%zeros
            prototype%poles = bessel_prototype%poles
            prototype%gain = bessel_prototype%gain
            prototype%status = 0
        else
            prototype = analog_design(order, [1.0_dp], ftype=family, rp=rp, rs=rs)
            if (prototype%status /= 0) return
        end if
        select case (mode)
        case ('low', 'lowpass')
            mapped = lp2lp_zpk(prototype%zeros, prototype%poles, prototype%gain, omega(1))
        case ('high', 'highpass')
            mapped = lp2hp_zpk(prototype%zeros, prototype%poles, prototype%gain, omega(1))
        case default
            left_root = sqrt(omega(1))
            right_root = sqrt(omega(2))
            center_limit = 0.5_dp*sqrt(huge(rate))
            if (right_root > 1.0_dp) then
                if (left_root > center_limit/right_root) return
            end if
            center = left_root*right_root
            bandwidth = omega(2)-omega(1)
            if (mode == 'band' .or. mode == 'bandpass') then
                mapped = lp2bp_zpk(prototype%zeros, prototype%poles, prototype%gain, &
                    center, bandwidth)
            else
                mapped = lp2bs_zpk(prototype%zeros, prototype%poles, prototype%gain, &
                    center, bandwidth)
            end if
        end select
        if (mapped%status /= 0) return
        if (.not. is_analog) then
            digital = bilinear_zpk(mapped%zeros, mapped%poles, mapped%gain, rate)
            if (digital%status /= 0) return
            if (any(abs(digital%poles) >= 1.0_dp)) return
            mapped = digital
        end if
        out%zeros = mapped%zeros
        out%poles = mapped%poles
        ! Follow the real-gain acceptance rule of the existing analog SOS designer.
        if (.not. ieee_is_finite(real(mapped%gain,dp))) return
        if (.not. ieee_is_finite(aimag(mapped%gain))) return
        if (abs(aimag(mapped%gain)) > &
                1.0e-8_dp*max(1.0_dp,abs(real(mapped%gain,dp)))) return
        out%gain = real(mapped%gain,dp)
        out%status = 0
    end function iirfilter_zpk
end module scifort_signal_zpk_design
