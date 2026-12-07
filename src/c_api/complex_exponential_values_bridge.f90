! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_complex_exponential_values_bridge
    !! Transport existing complex special functions without numerical changes.
    use scifort_kinds, only : dp
    use scifort_complex_exponential_integrals, only : native_exp1 => exp1_complex
    use scifort_complex_exponential_integrals, only : native_expi => expi_complex
    implicit none
    private
    public :: values_exp1
    public :: values_exp1_array
    public :: values_expi
    public :: values_expi_array
contains

    pure subroutine values_exp1(z, value, status)
        !! Evaluate native exp1 at one point.
        !! @dimension one = size(z)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        complex(dp), intent(in) :: z(:) !! shape (one); complex evaluation argument; see method branch conventions
        complex(dp), intent(out) :: value(:) !! shape (one); native function value; mathematical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape

        status = 1
        if (size(z) /= 1) return
        if (size(value) /= 1) return
        value(1) = native_exp1(z(1))
        status = 0
    end subroutine values_exp1

    pure subroutine values_exp1_array(z, value, status)
        !! Evaluate native exp1 on paired arrays; empty inputs are permitted.
        !! @dimension count = size(z)
        !! @require count >= 0
        complex(dp), intent(in) :: z(:) !! shape (count); complex evaluation argument; see method branch conventions
        complex(dp), intent(out) :: value(:) !! shape (count); native function value; mathematical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape
        integer :: i

        status = 1
        if (size(value) /= size(z)) return
        do i = 1, size(z)
            value(i) = native_exp1(z(i))
        end do
        status = 0
    end subroutine values_exp1_array

    pure subroutine values_expi(z, value, status)
        !! Evaluate native expi at one point.
        !! @dimension one = size(z)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        complex(dp), intent(in) :: z(:) !! shape (one); complex evaluation argument; see method branch conventions
        complex(dp), intent(out) :: value(:) !! shape (one); native function value; mathematical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape

        status = 1
        if (size(z) /= 1) return
        if (size(value) /= 1) return
        value(1) = native_expi(z(1))
        status = 0
    end subroutine values_expi

    pure subroutine values_expi_array(z, value, status)
        !! Evaluate native expi on paired arrays; empty inputs are permitted.
        !! @dimension count = size(z)
        !! @require count >= 0
        complex(dp), intent(in) :: z(:) !! shape (count); complex evaluation argument; see method branch conventions
        complex(dp), intent(out) :: value(:) !! shape (count); native function value; mathematical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape
        integer :: i

        status = 1
        if (size(value) /= size(z)) return
        do i = 1, size(z)
            value(i) = native_expi(z(i))
        end do
        status = 0
    end subroutine values_expi_array

end module scifort_complex_exponential_values_bridge
