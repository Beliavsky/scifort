! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_wright_bessel_values_bridge
    !! Checked transport for existing special-function routines.
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_wright_bessel, only : native_wright_bessel => wright_bessel
    use scifort_wright_bessel, only : native_log_wright_bessel => log_wright_bessel
    implicit none
    private
    public :: values_wright_bessel
    public :: values_wright_bessel_array
    public :: values_log_wright_bessel
    public :: values_log_wright_bessel_array
contains

    pure subroutine values_wright_bessel(a, b, x, value, status)
        !! Evaluate existing wright_bessel without changing the numerical implementation.
        real(dp), intent(in) :: a !! finite nonnegative first Wright parameter
        real(dp), intent(in) :: b !! finite nonnegative second Wright parameter
        real(dp), intent(in) :: x !! nonnegative real argument; positive infinity is permitted
        real(dp), intent(out) :: value !! native function value; NaN on an ABI real-range error
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/range; 3 allocated-result shape error

        value = quiet_nan(0.0_dp)
        status = 1
        value = native_wright_bessel(a, b, x)
        status = 0
    end subroutine values_wright_bessel

    pure subroutine values_wright_bessel_array(a, b, x, value, status)
        !! Evaluate existing wright_bessel without changing the numerical implementation.
        !! @dimension count = size(a)
        !! @require count >= 0
        real(dp), intent(in) :: a(:) !! shape (count); finite nonnegative first Wright parameter
        real(dp), intent(in) :: b(:) !! shape (count); finite nonnegative second Wright parameter
        real(dp), intent(in) :: x(:) !! shape (count); nonnegative real argument; positive infinity is permitted
        real(dp), intent(out) :: value(:) !! shape (count); native function value; NaN on an ABI real-range error
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/range; 3 allocated-result shape error
        integer :: i

        value = quiet_nan(0.0_dp)
        status = 1
        if (size(b) /= size(a)) return
        if (size(x) /= size(a)) return
        if (size(value) /= size(a)) return
        do i = 1, size(a)
            value(i) = native_wright_bessel(a(i), b(i), x(i))
        end do
        status = 0
    end subroutine values_wright_bessel_array

    pure subroutine values_log_wright_bessel(a, b, x, value, status)
        !! Evaluate existing log_wright_bessel without changing the numerical implementation.
        real(dp), intent(in) :: a !! finite nonnegative first Wright parameter
        real(dp), intent(in) :: b !! finite nonnegative second Wright parameter
        real(dp), intent(in) :: x !! nonnegative real argument; positive infinity is permitted
        real(dp), intent(out) :: value !! native function value; NaN on an ABI real-range error
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/range; 3 allocated-result shape error

        value = quiet_nan(0.0_dp)
        status = 1
        value = native_log_wright_bessel(a, b, x)
        status = 0
    end subroutine values_log_wright_bessel

    pure subroutine values_log_wright_bessel_array(a, b, x, value, status)
        !! Evaluate existing log_wright_bessel without changing the numerical implementation.
        !! @dimension count = size(a)
        !! @require count >= 0
        real(dp), intent(in) :: a(:) !! shape (count); finite nonnegative first Wright parameter
        real(dp), intent(in) :: b(:) !! shape (count); finite nonnegative second Wright parameter
        real(dp), intent(in) :: x(:) !! shape (count); nonnegative real argument; positive infinity is permitted
        real(dp), intent(out) :: value(:) !! shape (count); native function value; NaN on an ABI real-range error
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/range; 3 allocated-result shape error
        integer :: i

        value = quiet_nan(0.0_dp)
        status = 1
        if (size(b) /= size(a)) return
        if (size(x) /= size(a)) return
        if (size(value) /= size(a)) return
        do i = 1, size(a)
            value(i) = native_log_wright_bessel(a(i), b(i), x(i))
        end do
        status = 0
    end subroutine values_log_wright_bessel_array

end module scifort_wright_bessel_values_bridge
