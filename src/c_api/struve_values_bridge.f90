! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_struve_values_bridge
    !! Checked transport for existing special-function routines.
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_struve, only : native_struve => struve
    use scifort_struve, only : native_modstruve => modstruve
    use scifort_struve, only : native_itstruve0 => itstruve0
    use scifort_struve, only : native_it2struve0 => it2struve0
    use scifort_struve, only : native_itmodstruve0 => itmodstruve0
    implicit none
    private
    public :: values_struve
    public :: values_struve_array
    public :: values_modstruve
    public :: values_modstruve_array
    public :: values_itstruve0
    public :: values_itstruve0_array
    public :: values_it2struve0
    public :: values_it2struve0_array
    public :: values_itmodstruve0
    public :: values_itmodstruve0_array
contains

    pure subroutine values_struve(v, x, value, status)
        !! Evaluate existing struve without changing the numerical implementation.
        real(dp), intent(in) :: v !! real order; finite ABI values require abs(v)<=32766
        real(dp), intent(in) :: x !! real argument; integral helpers require finite abs(x)<=1e6
        real(dp), intent(out) :: value !! native function value; NaN on an ABI real-range error
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/range; 3 allocated-result shape error

        value = quiet_nan(0.0_dp)
        status = 1
        if (ieee_is_finite(v) .and. abs(v) > 32766.0_dp) return
        value = native_struve(v, x)
        status = 0
    end subroutine values_struve

    pure subroutine values_struve_array(v, x, value, status)
        !! Evaluate existing struve without changing the numerical implementation.
        !! @dimension count = size(v)
        !! @require count >= 0
        real(dp), intent(in) :: v(:) !! shape (count); real order; finite ABI values require abs(v)<=32766
        real(dp), intent(in) :: x(:) !! shape (count); real argument; integral helpers require finite abs(x)<=1e6
        real(dp), intent(out) :: value(:) !! shape (count); native function value; NaN on an ABI real-range error
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/range; 3 allocated-result shape error
        integer :: i

        value = quiet_nan(0.0_dp)
        status = 1
        if (size(x) /= size(v)) return
        if (size(value) /= size(v)) return
        if (any(ieee_is_finite(v) .and. abs(v) > 32766.0_dp)) return
        do i = 1, size(v)
            value(i) = native_struve(v(i), x(i))
        end do
        status = 0
    end subroutine values_struve_array

    pure subroutine values_modstruve(v, x, value, status)
        !! Evaluate existing modstruve without changing the numerical implementation.
        real(dp), intent(in) :: v !! real order; finite ABI values require abs(v)<=32766
        real(dp), intent(in) :: x !! real argument; integral helpers require finite abs(x)<=1e6
        real(dp), intent(out) :: value !! native function value; NaN on an ABI real-range error
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/range; 3 allocated-result shape error

        value = quiet_nan(0.0_dp)
        status = 1
        if (ieee_is_finite(v) .and. abs(v) > 32766.0_dp) return
        value = native_modstruve(v, x)
        status = 0
    end subroutine values_modstruve

    pure subroutine values_modstruve_array(v, x, value, status)
        !! Evaluate existing modstruve without changing the numerical implementation.
        !! @dimension count = size(v)
        !! @require count >= 0
        real(dp), intent(in) :: v(:) !! shape (count); real order; finite ABI values require abs(v)<=32766
        real(dp), intent(in) :: x(:) !! shape (count); real argument; integral helpers require finite abs(x)<=1e6
        real(dp), intent(out) :: value(:) !! shape (count); native function value; NaN on an ABI real-range error
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/range; 3 allocated-result shape error
        integer :: i

        value = quiet_nan(0.0_dp)
        status = 1
        if (size(x) /= size(v)) return
        if (size(value) /= size(v)) return
        if (any(ieee_is_finite(v) .and. abs(v) > 32766.0_dp)) return
        do i = 1, size(v)
            value(i) = native_modstruve(v(i), x(i))
        end do
        status = 0
    end subroutine values_modstruve_array

    pure subroutine values_itstruve0(x, value, status)
        !! Evaluate existing itstruve0 without changing the numerical implementation.
        real(dp), intent(in) :: x !! real argument; integral helpers require finite abs(x)<=1e6
        real(dp), intent(out) :: value !! native function value; NaN on an ABI real-range error
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/range; 3 allocated-result shape error

        value = quiet_nan(0.0_dp)
        status = 1
        if (ieee_is_finite(x) .and. abs(x) > 1.0e6_dp) return
        value = native_itstruve0(x)
        status = 0
    end subroutine values_itstruve0

    pure subroutine values_itstruve0_array(x, value, status)
        !! Evaluate existing itstruve0 without changing the numerical implementation.
        !! @dimension count = size(x)
        !! @require count >= 0
        real(dp), intent(in) :: x(:) !! shape (count); real argument; integral helpers require finite abs(x)<=1e6
        real(dp), intent(out) :: value(:) !! shape (count); native function value; NaN on an ABI real-range error
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/range; 3 allocated-result shape error
        integer :: i

        value = quiet_nan(0.0_dp)
        status = 1
        if (size(value) /= size(x)) return
        if (any(ieee_is_finite(x) .and. abs(x) > 1.0e6_dp)) return
        do i = 1, size(x)
            value(i) = native_itstruve0(x(i))
        end do
        status = 0
    end subroutine values_itstruve0_array

    pure subroutine values_it2struve0(x, value, status)
        !! Evaluate existing it2struve0 without changing the numerical implementation.
        real(dp), intent(in) :: x !! real argument; integral helpers require finite abs(x)<=1e6
        real(dp), intent(out) :: value !! native function value; NaN on an ABI real-range error
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/range; 3 allocated-result shape error

        value = quiet_nan(0.0_dp)
        status = 1
        if (ieee_is_finite(x) .and. abs(x) > 1.0e6_dp) return
        value = native_it2struve0(x)
        status = 0
    end subroutine values_it2struve0

    pure subroutine values_it2struve0_array(x, value, status)
        !! Evaluate existing it2struve0 without changing the numerical implementation.
        !! @dimension count = size(x)
        !! @require count >= 0
        real(dp), intent(in) :: x(:) !! shape (count); real argument; integral helpers require finite abs(x)<=1e6
        real(dp), intent(out) :: value(:) !! shape (count); native function value; NaN on an ABI real-range error
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/range; 3 allocated-result shape error
        integer :: i

        value = quiet_nan(0.0_dp)
        status = 1
        if (size(value) /= size(x)) return
        if (any(ieee_is_finite(x) .and. abs(x) > 1.0e6_dp)) return
        do i = 1, size(x)
            value(i) = native_it2struve0(x(i))
        end do
        status = 0
    end subroutine values_it2struve0_array

    pure subroutine values_itmodstruve0(x, value, status)
        !! Evaluate existing itmodstruve0 without changing the numerical implementation.
        real(dp), intent(in) :: x !! real argument; integral helpers require finite abs(x)<=1e6
        real(dp), intent(out) :: value !! native function value; NaN on an ABI real-range error
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/range; 3 allocated-result shape error

        value = quiet_nan(0.0_dp)
        status = 1
        if (ieee_is_finite(x) .and. abs(x) > 1.0e6_dp) return
        value = native_itmodstruve0(x)
        status = 0
    end subroutine values_itmodstruve0

    pure subroutine values_itmodstruve0_array(x, value, status)
        !! Evaluate existing itmodstruve0 without changing the numerical implementation.
        !! @dimension count = size(x)
        !! @require count >= 0
        real(dp), intent(in) :: x(:) !! shape (count); real argument; integral helpers require finite abs(x)<=1e6
        real(dp), intent(out) :: value(:) !! shape (count); native function value; NaN on an ABI real-range error
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/range; 3 allocated-result shape error
        integer :: i

        value = quiet_nan(0.0_dp)
        status = 1
        if (size(value) /= size(x)) return
        if (any(ieee_is_finite(x) .and. abs(x) > 1.0e6_dp)) return
        do i = 1, size(x)
            value(i) = native_itmodstruve0(x(i))
        end do
        status = 0
    end subroutine values_itmodstruve0_array

end module scifort_struve_values_bridge
