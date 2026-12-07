! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_bessel_misc_values_bridge
    !! Checked transport for existing special-function routines.
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_bessel_misc, only : native_besselpoly => besselpoly
    use scifort_bessel_misc, only : native_lmbda => lmbda
    implicit none
    private
    public :: values_besselpoly
    public :: values_besselpoly_array
    public :: values_lmbda
contains

    pure subroutine values_besselpoly(a, lmb, nu, value, status)
        !! Evaluate existing besselpoly without changing the numerical implementation.
        real(dp), intent(in) :: a !! finite nonnegative Bessel scale; ABI maximum 1e6
        real(dp), intent(in) :: lmb !! finite real power on the integration variable
        real(dp), intent(in) :: nu !! finite real Bessel order; ABI abs(nu)<=32766
        real(dp), intent(out) :: value !! native function value; NaN on an ABI real-range error
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/range; 3 allocated-result shape error

        value = quiet_nan(0.0_dp)
        status = 1
        if (ieee_is_finite(a) .and. a > 1.0e6_dp) return
        if (ieee_is_finite(nu) .and. abs(nu) > 32766.0_dp) return
        value = native_besselpoly(a, lmb, nu)
        status = 0
    end subroutine values_besselpoly

    pure subroutine values_besselpoly_array(a, lmb, nu, value, status)
        !! Evaluate existing besselpoly without changing the numerical implementation.
        !! @dimension count = size(a)
        !! @require count >= 0
        real(dp), intent(in) :: a(:) !! shape (count); finite nonnegative Bessel scale; ABI maximum 1e6
        real(dp), intent(in) :: lmb(:) !! shape (count); finite real power on the integration variable
        real(dp), intent(in) :: nu(:) !! shape (count); finite real Bessel order; ABI abs(nu)<=32766
        real(dp), intent(out) :: value(:) !! shape (count); native function value; NaN on an ABI real-range error
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/range; 3 allocated-result shape error
        integer :: i

        value = quiet_nan(0.0_dp)
        status = 1
        if (size(lmb) /= size(a)) return
        if (size(nu) /= size(a)) return
        if (size(value) /= size(a)) return
        if (any(ieee_is_finite(a) .and. a > 1.0e6_dp)) return
        if (any(ieee_is_finite(nu) .and. abs(nu) > 32766.0_dp)) return
        do i = 1, size(a)
            value(i) = native_besselpoly(a(i), lmb(i), nu(i))
        end do
        status = 0
    end subroutine values_besselpoly_array

    pure subroutine values_lmbda(v, x, values, derivatives, status)
        !! Successful count=int(v)+1; orders frac(v), frac(v)+1, ..., v.
        !! @dimension count = size(values)
        !! @require count >= 1
        real(dp), intent(in) :: v !! highest Lambda order, finite and in 0..100000
        real(dp), intent(in) :: x !! finite real Lambda evaluation argument
        real(dp), allocatable, intent(out) :: values(:) !! shape (count); Lambda values in ascending order, starting at frac(v)
        real(dp), allocatable, intent(out) :: derivatives(:) !! shape (count); corresponding derivatives with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/range; 3 allocated-result shape error

        call native_lmbda(v, x, values, derivatives, status)
    end subroutine values_lmbda

end module scifort_bessel_misc_values_bridge
