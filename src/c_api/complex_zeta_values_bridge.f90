! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_complex_zeta_values_bridge
    !! Checked complex transport; native numerical kernels are unchanged.
    use scifort_kinds, only : dp
    use scifort_zeta, only : native_zeta => zeta
    implicit none
    private
    public :: values_zeta
    public :: values_zeta_array
contains

    pure subroutine values_zeta(z, value, status)
        !! Evaluate complex Riemann zeta, including native real-axis dispatch.
        !! Nonreal native bounds: abs(real(z))<=1e4 and abs(aimag(z))<=1e5.
        !! Native range and overflow failures return NaNs with status zero.
        !! @dimension one = size(z)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        complex(dp), intent(in) :: z(:) !! shape (one); complex evaluation point; native branch and range conventions apply
        complex(dp), intent(out) :: value(:) !! shape (one); native complex result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid shape or ABI range

        status = 1
        if (size(z) /= 1 .or. size(value) /= 1) return
        value(1) = native_zeta(z(1))
        status = 0
    end subroutine values_zeta

    pure subroutine values_zeta_array(z, value, status)
        !! Evaluate complex Riemann zeta, including native real-axis dispatch.
        !! Nonreal native bounds: abs(real(z))<=1e4 and abs(aimag(z))<=1e5.
        !! Native range and overflow failures return NaNs with status zero.
        !! @dimension count = size(z)
        !! @require count >= 0
        complex(dp), intent(in) :: z(:) !! shape (count); complex evaluation point; native branch and range conventions apply
        complex(dp), intent(out) :: value(:) !! shape (count); native complex result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid shape or ABI range
        integer :: i

        status = 1
        if (size(value) /= size(z)) return
        do i = 1, size(z)
            value(i) = native_zeta(z(i))
        end do
        status = 0
    end subroutine values_zeta_array

end module scifort_complex_zeta_values_bridge
