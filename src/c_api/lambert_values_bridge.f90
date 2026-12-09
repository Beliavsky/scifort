! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_lambert_values_bridge
    use scifort_kinds, only : dp
    use scifort_lambert_w, only : native_lambertw=>lambertw, &
        native_wrightomega=>wrightomega
    implicit none
    private
    public :: values_lambertw
    public :: values_lambertw_array
    public :: values_wrightomega
    public :: values_wrightomega_array
    public :: values_wrightomega_real
    public :: values_wrightomega_real_array
contains

    pure subroutine values_lambertw(z, k, tol, value, status)
        !! Evaluate native lambertw without changing numerical conventions.
        !! @dimension one = size(z)
        !! @require one >= 1
        !! Single-point calls require one = 1.
        complex(dp), intent(in) :: z(:) !! shape (one); complex Lambert or Wright evaluation argument
        integer, intent(in) :: k !! integer Lambert W branch index; default zero in Python
        real(dp), intent(in) :: tol !! positive finite requested tolerance; native minimum is eight times epsilon
        complex(dp), intent(out) :: value(:) !! shape (one); native function value; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid transport shape

        status = 1
        if (size(z) /= 1 .or. size(value) /= 1) return
        value(1) = native_lambertw(z(1), k, tol)
        status = 0
    end subroutine values_lambertw

    pure subroutine values_lambertw_array(z, k, tol, value, status)
        !! Evaluate native lambertw without changing numerical conventions.
        !! @dimension count = size(z)
        !! @require count >= 0
        complex(dp), intent(in) :: z(:) !! shape (count); complex Lambert or Wright evaluation argument
        integer, intent(in) :: k !! integer Lambert W branch index; default zero in Python
        real(dp), intent(in) :: tol !! positive finite requested tolerance; native minimum is eight times epsilon
        complex(dp), intent(out) :: value(:) !! shape (count); native function value; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid transport shape
        integer :: i

        status = 1
        if (size(value) /= size(z)) return
        do i = 1, size(z)
            value(i) = native_lambertw(z(i), k, tol)
        end do
        status = 0
    end subroutine values_lambertw_array

    pure subroutine values_wrightomega(z, value, status)
        !! Evaluate native wrightomega without changing numerical conventions.
        !! @dimension one = size(z)
        !! @require one >= 1
        !! Single-point calls require one = 1.
        complex(dp), intent(in) :: z(:) !! shape (one); complex Lambert or Wright evaluation argument
        complex(dp), intent(out) :: value(:) !! shape (one); native function value; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid transport shape

        status = 1
        if (size(z) /= 1 .or. size(value) /= 1) return
        value(1) = native_wrightomega(z(1))
        status = 0
    end subroutine values_wrightomega

    pure subroutine values_wrightomega_array(z, value, status)
        !! Evaluate native wrightomega without changing numerical conventions.
        !! @dimension count = size(z)
        !! @require count >= 0
        complex(dp), intent(in) :: z(:) !! shape (count); complex Lambert or Wright evaluation argument
        complex(dp), intent(out) :: value(:) !! shape (count); native function value; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid transport shape
        integer :: i

        status = 1
        if (size(value) /= size(z)) return
        do i = 1, size(z)
            value(i) = native_wrightomega(z(i))
        end do
        status = 0
    end subroutine values_wrightomega_array

    pure subroutine values_wrightomega_real(x, value, status)
        !! Evaluate native wrightomega_real without changing numerical conventions.
        real(dp), intent(in) :: x !! real Wright omega argument
        real(dp), intent(out) :: value !! native function value; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid transport shape

        status = 1
        value = native_wrightomega(x)
        status = 0
    end subroutine values_wrightomega_real

    pure subroutine values_wrightomega_real_array(x, value, status)
        !! Evaluate native wrightomega_real without changing numerical conventions.
        !! @dimension count = size(x)
        !! @require count >= 0
        real(dp), intent(in) :: x(:) !! shape (count); real Wright omega argument
        real(dp), intent(out) :: value(:) !! shape (count); native function value; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid transport shape
        integer :: i

        status = 1
        if (size(value) /= size(x)) return
        do i = 1, size(x)
            value(i) = native_wrightomega(x(i))
        end do
        status = 0
    end subroutine values_wrightomega_real_array

end module scifort_lambert_values_bridge
