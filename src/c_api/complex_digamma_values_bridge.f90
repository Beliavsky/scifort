! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_complex_digamma_values_bridge
    !! Checked complex transport; native numerical kernels are unchanged.
    use scifort_kinds, only : dp
    use scifort_complex_digamma, only : native_digamma => digamma_complex
    use scifort_complex_digamma, only : native_psi => psi_complex
    implicit none
    private
    public :: values_digamma
    public :: values_digamma_array
    public :: values_psi
    public :: values_psi_array
contains

    pure subroutine values_digamma(z, value, status)
        !! Evaluate complex digamma using native recurrence and reflection.
        !! @dimension one = size(z)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        complex(dp), intent(in) :: z(:) !! shape (one); complex evaluation point; native branch and range conventions apply
        complex(dp), intent(out) :: value(:) !! shape (one); native complex result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid shape or ABI range

        status = 1
        if (size(z) /= 1 .or. size(value) /= 1) return
        value(1) = native_digamma(z(1))
        status = 0
    end subroutine values_digamma

    pure subroutine values_digamma_array(z, value, status)
        !! Evaluate complex digamma using native recurrence and reflection.
        !! @dimension count = size(z)
        !! @require count >= 0
        complex(dp), intent(in) :: z(:) !! shape (count); complex evaluation point; native branch and range conventions apply
        complex(dp), intent(out) :: value(:) !! shape (count); native complex result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid shape or ABI range
        integer :: i

        status = 1
        if (size(value) /= size(z)) return
        do i = 1, size(z)
            value(i) = native_digamma(z(i))
        end do
        status = 0
    end subroutine values_digamma_array

    pure subroutine values_psi(z, value, status)
        !! Evaluate complex psi, the native digamma alias.
        !! @dimension one = size(z)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        complex(dp), intent(in) :: z(:) !! shape (one); complex evaluation point; native branch and range conventions apply
        complex(dp), intent(out) :: value(:) !! shape (one); native complex result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid shape or ABI range

        status = 1
        if (size(z) /= 1 .or. size(value) /= 1) return
        value(1) = native_psi(z(1))
        status = 0
    end subroutine values_psi

    pure subroutine values_psi_array(z, value, status)
        !! Evaluate complex psi, the native digamma alias.
        !! @dimension count = size(z)
        !! @require count >= 0
        complex(dp), intent(in) :: z(:) !! shape (count); complex evaluation point; native branch and range conventions apply
        complex(dp), intent(out) :: value(:) !! shape (count); native complex result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid shape or ABI range
        integer :: i

        status = 1
        if (size(value) /= size(z)) return
        do i = 1, size(z)
            value(i) = native_psi(z(i))
        end do
        status = 0
    end subroutine values_psi_array

end module scifort_complex_digamma_values_bridge
