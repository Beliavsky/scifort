! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_complex_error_values_bridge
    !! Transport existing complex special functions without numerical changes.
    use scifort_kinds, only : dp
    use scifort_faddeeva, only : native_wofz => wofz
    use scifort_faddeeva, only : native_erf => erf_complex
    use scifort_faddeeva, only : native_erfc => erfc_complex
    use scifort_faddeeva, only : native_erfcx => erfcx_complex
    use scifort_faddeeva, only : native_erfi => erfi_complex
    use scifort_faddeeva, only : native_dawsn => dawsn_complex
    use scifort_faddeeva, only : native_fresnel => fresnel_complex
    use scifort_faddeeva, only : native_modfresnelp => modfresnelp
    use scifort_faddeeva, only : native_modfresnelm => modfresnelm
    use scifort_faddeeva, only : native_voigt_profile => voigt_profile
    implicit none
    private
    public :: values_wofz
    public :: values_wofz_array
    public :: values_erf
    public :: values_erf_array
    public :: values_erfc
    public :: values_erfc_array
    public :: values_erfcx
    public :: values_erfcx_array
    public :: values_erfi
    public :: values_erfi_array
    public :: values_dawsn
    public :: values_dawsn_array
    public :: values_fresnel
    public :: values_fresnel_array
    public :: values_modfresnelp
    public :: values_modfresnelp_array
    public :: values_modfresnelm
    public :: values_modfresnelm_array
    public :: values_voigt_profile
    public :: values_voigt_profile_array
contains

    pure subroutine values_wofz(z, value, status)
        !! Evaluate native wofz at one point.
        !! @dimension one = size(z)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        complex(dp), intent(in) :: z(:) !! shape (one); complex evaluation argument; see method branch conventions
        complex(dp), intent(out) :: value(:) !! shape (one); native function value; mathematical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape

        status = 1
        if (size(z) /= 1) return
        if (size(value) /= 1) return
        value(1) = native_wofz(z(1))
        status = 0
    end subroutine values_wofz

    pure subroutine values_wofz_array(z, value, status)
        !! Evaluate native wofz on paired arrays; empty inputs are permitted.
        !! @dimension count = size(z)
        !! @require count >= 0
        complex(dp), intent(in) :: z(:) !! shape (count); complex evaluation argument; see method branch conventions
        complex(dp), intent(out) :: value(:) !! shape (count); native function value; mathematical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape
        integer :: i

        status = 1
        if (size(value) /= size(z)) return
        do i = 1, size(z)
            value(i) = native_wofz(z(i))
        end do
        status = 0
    end subroutine values_wofz_array

    pure subroutine values_erf(z, value, status)
        !! Evaluate native erf at one point.
        !! @dimension one = size(z)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        complex(dp), intent(in) :: z(:) !! shape (one); complex evaluation argument; see method branch conventions
        complex(dp), intent(out) :: value(:) !! shape (one); native function value; mathematical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape

        status = 1
        if (size(z) /= 1) return
        if (size(value) /= 1) return
        value(1) = native_erf(z(1))
        status = 0
    end subroutine values_erf

    pure subroutine values_erf_array(z, value, status)
        !! Evaluate native erf on paired arrays; empty inputs are permitted.
        !! @dimension count = size(z)
        !! @require count >= 0
        complex(dp), intent(in) :: z(:) !! shape (count); complex evaluation argument; see method branch conventions
        complex(dp), intent(out) :: value(:) !! shape (count); native function value; mathematical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape
        integer :: i

        status = 1
        if (size(value) /= size(z)) return
        do i = 1, size(z)
            value(i) = native_erf(z(i))
        end do
        status = 0
    end subroutine values_erf_array

    pure subroutine values_erfc(z, value, status)
        !! Evaluate native erfc at one point.
        !! @dimension one = size(z)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        complex(dp), intent(in) :: z(:) !! shape (one); complex evaluation argument; see method branch conventions
        complex(dp), intent(out) :: value(:) !! shape (one); native function value; mathematical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape

        status = 1
        if (size(z) /= 1) return
        if (size(value) /= 1) return
        value(1) = native_erfc(z(1))
        status = 0
    end subroutine values_erfc

    pure subroutine values_erfc_array(z, value, status)
        !! Evaluate native erfc on paired arrays; empty inputs are permitted.
        !! @dimension count = size(z)
        !! @require count >= 0
        complex(dp), intent(in) :: z(:) !! shape (count); complex evaluation argument; see method branch conventions
        complex(dp), intent(out) :: value(:) !! shape (count); native function value; mathematical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape
        integer :: i

        status = 1
        if (size(value) /= size(z)) return
        do i = 1, size(z)
            value(i) = native_erfc(z(i))
        end do
        status = 0
    end subroutine values_erfc_array

    pure subroutine values_erfcx(z, value, status)
        !! Evaluate native erfcx at one point.
        !! @dimension one = size(z)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        complex(dp), intent(in) :: z(:) !! shape (one); complex evaluation argument; see method branch conventions
        complex(dp), intent(out) :: value(:) !! shape (one); native function value; mathematical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape

        status = 1
        if (size(z) /= 1) return
        if (size(value) /= 1) return
        value(1) = native_erfcx(z(1))
        status = 0
    end subroutine values_erfcx

    pure subroutine values_erfcx_array(z, value, status)
        !! Evaluate native erfcx on paired arrays; empty inputs are permitted.
        !! @dimension count = size(z)
        !! @require count >= 0
        complex(dp), intent(in) :: z(:) !! shape (count); complex evaluation argument; see method branch conventions
        complex(dp), intent(out) :: value(:) !! shape (count); native function value; mathematical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape
        integer :: i

        status = 1
        if (size(value) /= size(z)) return
        do i = 1, size(z)
            value(i) = native_erfcx(z(i))
        end do
        status = 0
    end subroutine values_erfcx_array

    pure subroutine values_erfi(z, value, status)
        !! Evaluate native erfi at one point.
        !! @dimension one = size(z)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        complex(dp), intent(in) :: z(:) !! shape (one); complex evaluation argument; see method branch conventions
        complex(dp), intent(out) :: value(:) !! shape (one); native function value; mathematical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape

        status = 1
        if (size(z) /= 1) return
        if (size(value) /= 1) return
        value(1) = native_erfi(z(1))
        status = 0
    end subroutine values_erfi

    pure subroutine values_erfi_array(z, value, status)
        !! Evaluate native erfi on paired arrays; empty inputs are permitted.
        !! @dimension count = size(z)
        !! @require count >= 0
        complex(dp), intent(in) :: z(:) !! shape (count); complex evaluation argument; see method branch conventions
        complex(dp), intent(out) :: value(:) !! shape (count); native function value; mathematical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape
        integer :: i

        status = 1
        if (size(value) /= size(z)) return
        do i = 1, size(z)
            value(i) = native_erfi(z(i))
        end do
        status = 0
    end subroutine values_erfi_array

    pure subroutine values_dawsn(z, value, status)
        !! Evaluate native dawsn at one point.
        !! @dimension one = size(z)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        complex(dp), intent(in) :: z(:) !! shape (one); complex evaluation argument; see method branch conventions
        complex(dp), intent(out) :: value(:) !! shape (one); native function value; mathematical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape

        status = 1
        if (size(z) /= 1) return
        if (size(value) /= 1) return
        value(1) = native_dawsn(z(1))
        status = 0
    end subroutine values_dawsn

    pure subroutine values_dawsn_array(z, value, status)
        !! Evaluate native dawsn on paired arrays; empty inputs are permitted.
        !! @dimension count = size(z)
        !! @require count >= 0
        complex(dp), intent(in) :: z(:) !! shape (count); complex evaluation argument; see method branch conventions
        complex(dp), intent(out) :: value(:) !! shape (count); native function value; mathematical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape
        integer :: i

        status = 1
        if (size(value) /= size(z)) return
        do i = 1, size(z)
            value(i) = native_dawsn(z(i))
        end do
        status = 0
    end subroutine values_dawsn_array

    pure subroutine values_fresnel(z, s, c, status)
        !! Evaluate native fresnel at one point.
        !! @dimension one = size(z)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        complex(dp), intent(in) :: z(:) !! shape (one); complex evaluation argument; see method branch conventions
        complex(dp), intent(out) :: s(:) !! shape (one); complex Fresnel sine integral
        complex(dp), intent(out) :: c(:) !! shape (one); complex Fresnel cosine integral
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape

        status = 1
        if (size(z) /= 1) return
        if (size(s) /= 1) return
        if (size(c) /= 1) return
        call native_fresnel(z(1), s(1), c(1))
        status = 0
    end subroutine values_fresnel

    pure subroutine values_fresnel_array(z, s, c, status)
        !! Evaluate native fresnel on paired arrays; empty inputs are permitted.
        !! @dimension count = size(z)
        !! @require count >= 0
        complex(dp), intent(in) :: z(:) !! shape (count); complex evaluation argument; see method branch conventions
        complex(dp), intent(out) :: s(:) !! shape (count); complex Fresnel sine integral
        complex(dp), intent(out) :: c(:) !! shape (count); complex Fresnel cosine integral
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape
        integer :: i

        status = 1
        if (size(s) /= size(z)) return
        if (size(c) /= size(z)) return
        do i = 1, size(z)
            call native_fresnel(z(i), s(i), c(i))
        end do
        status = 0
    end subroutine values_fresnel_array

    pure subroutine values_modfresnelp(x, fp, kp, status)
        !! Evaluate native modfresnelp at one point.
        !! @dimension one = size(fp)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        real(dp), intent(in) :: x !! real lower limit of the modified Fresnel tail integral
        complex(dp), intent(out) :: fp(:) !! shape (one); positive-phase modified Fresnel tail integral
        complex(dp), intent(out) :: kp(:) !! shape (one); scaled positive-phase modified Fresnel tail integral
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape

        status = 1
        if (size(fp) /= 1) return
        if (size(kp) /= 1) return
        call native_modfresnelp(x, fp(1), kp(1))
        status = 0
    end subroutine values_modfresnelp

    pure subroutine values_modfresnelp_array(x, fp, kp, status)
        !! Evaluate native modfresnelp on paired arrays; empty inputs are permitted.
        !! @dimension count = size(x)
        !! @require count >= 0
        real(dp), intent(in) :: x(:) !! shape (count); real lower limit of the modified Fresnel tail integral
        complex(dp), intent(out) :: fp(:) !! shape (count); positive-phase modified Fresnel tail integral
        complex(dp), intent(out) :: kp(:) !! shape (count); scaled positive-phase modified Fresnel tail integral
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape
        integer :: i

        status = 1
        if (size(fp) /= size(x)) return
        if (size(kp) /= size(x)) return
        do i = 1, size(x)
            call native_modfresnelp(x(i), fp(i), kp(i))
        end do
        status = 0
    end subroutine values_modfresnelp_array

    pure subroutine values_modfresnelm(x, fm, km, status)
        !! Evaluate native modfresnelm at one point.
        !! @dimension one = size(fm)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        real(dp), intent(in) :: x !! real lower limit of the modified Fresnel tail integral
        complex(dp), intent(out) :: fm(:) !! shape (one); negative-phase modified Fresnel tail integral
        complex(dp), intent(out) :: km(:) !! shape (one); scaled negative-phase modified Fresnel tail integral
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape

        status = 1
        if (size(fm) /= 1) return
        if (size(km) /= 1) return
        call native_modfresnelm(x, fm(1), km(1))
        status = 0
    end subroutine values_modfresnelm

    pure subroutine values_modfresnelm_array(x, fm, km, status)
        !! Evaluate native modfresnelm on paired arrays; empty inputs are permitted.
        !! @dimension count = size(x)
        !! @require count >= 0
        real(dp), intent(in) :: x(:) !! shape (count); real lower limit of the modified Fresnel tail integral
        complex(dp), intent(out) :: fm(:) !! shape (count); negative-phase modified Fresnel tail integral
        complex(dp), intent(out) :: km(:) !! shape (count); scaled negative-phase modified Fresnel tail integral
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape
        integer :: i

        status = 1
        if (size(fm) /= size(x)) return
        if (size(km) /= size(x)) return
        do i = 1, size(x)
            call native_modfresnelm(x(i), fm(i), km(i))
        end do
        status = 0
    end subroutine values_modfresnelm_array

    pure subroutine values_voigt_profile(x, sigma, gamma, value, status)
        !! Evaluate native voigt_profile at one point.
        real(dp), intent(in) :: x !! real profile coordinate
        real(dp), intent(in) :: sigma !! Gaussian standard deviation parameter; native signed widths are retained
        real(dp), intent(in) :: gamma !! Cauchy half width parameter; native signed widths are retained
        real(dp), intent(out) :: value !! native function value; mathematical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape

        status = 1
        value = native_voigt_profile(x, sigma, gamma)
        status = 0
    end subroutine values_voigt_profile

    pure subroutine values_voigt_profile_array(x, sigma, gamma, value, status)
        !! Evaluate native voigt_profile on paired arrays; empty inputs are permitted.
        !! @dimension count = size(x)
        !! @require count >= 0
        real(dp), intent(in) :: x(:) !! shape (count); real profile coordinate
        real(dp), intent(in) :: sigma(:) !! shape (count); Gaussian standard deviation parameter; native signed widths are retained
        real(dp), intent(in) :: gamma(:) !! shape (count); Cauchy half width parameter; native signed widths are retained
        real(dp), intent(out) :: value(:) !! shape (count); native function value; mathematical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape
        integer :: i

        status = 1
        if (size(sigma) /= size(x)) return
        if (size(gamma) /= size(x)) return
        if (size(value) /= size(x)) return
        do i = 1, size(x)
            value(i) = native_voigt_profile(x(i), sigma(i), gamma(i))
        end do
        status = 0
    end subroutine values_voigt_profile_array

end module scifort_complex_error_values_bridge
