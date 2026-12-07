! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_complex_sine_values_bridge
    !! Transport existing complex special functions without numerical changes.
    use scifort_kinds, only : dp
    use scifort_complex_sine_integrals, only : native_sici => sici_complex
    use scifort_complex_sine_integrals, only : native_shichi => shichi_complex
    implicit none
    private
    public :: values_sici
    public :: values_sici_array
    public :: values_shichi
    public :: values_shichi_array
contains

    pure subroutine values_sici(z, si, ci, status)
        !! Evaluate native sici at one point.
        !! @dimension one = size(z)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        complex(dp), intent(in) :: z(:) !! shape (one); complex evaluation argument; see method branch conventions
        complex(dp), intent(out) :: si(:) !! shape (one); complex sine integral
        complex(dp), intent(out) :: ci(:) !! shape (one); complex cosine integral
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape

        status = 1
        if (size(z) /= 1) return
        if (size(si) /= 1) return
        if (size(ci) /= 1) return
        call native_sici(z(1), si(1), ci(1))
        status = 0
    end subroutine values_sici

    pure subroutine values_sici_array(z, si, ci, status)
        !! Evaluate native sici on paired arrays; empty inputs are permitted.
        !! @dimension count = size(z)
        !! @require count >= 0
        complex(dp), intent(in) :: z(:) !! shape (count); complex evaluation argument; see method branch conventions
        complex(dp), intent(out) :: si(:) !! shape (count); complex sine integral
        complex(dp), intent(out) :: ci(:) !! shape (count); complex cosine integral
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape
        integer :: i

        status = 1
        if (size(si) /= size(z)) return
        if (size(ci) /= size(z)) return
        do i = 1, size(z)
            call native_sici(z(i), si(i), ci(i))
        end do
        status = 0
    end subroutine values_sici_array

    pure subroutine values_shichi(z, shi, chi, status)
        !! Evaluate native shichi at one point.
        !! @dimension one = size(z)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        complex(dp), intent(in) :: z(:) !! shape (one); complex evaluation argument; see method branch conventions
        complex(dp), intent(out) :: shi(:) !! shape (one); complex hyperbolic sine integral
        complex(dp), intent(out) :: chi(:) !! shape (one); complex hyperbolic cosine integral
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape

        status = 1
        if (size(z) /= 1) return
        if (size(shi) /= 1) return
        if (size(chi) /= 1) return
        call native_shichi(z(1), shi(1), chi(1))
        status = 0
    end subroutine values_shichi

    pure subroutine values_shichi_array(z, shi, chi, status)
        !! Evaluate native shichi on paired arrays; empty inputs are permitted.
        !! @dimension count = size(z)
        !! @require count >= 0
        complex(dp), intent(in) :: z(:) !! shape (count); complex evaluation argument; see method branch conventions
        complex(dp), intent(out) :: shi(:) !! shape (count); complex hyperbolic sine integral
        complex(dp), intent(out) :: chi(:) !! shape (count); complex hyperbolic cosine integral
        integer, intent(out) :: status !! 0 valid call, including numerical NaNs; 1 invalid transport shape
        integer :: i

        status = 1
        if (size(shi) /= size(z)) return
        if (size(chi) /= size(z)) return
        do i = 1, size(z)
            call native_shichi(z(i), shi(i), chi(i))
        end do
        status = 0
    end subroutine values_shichi_array

end module scifort_complex_sine_values_bridge
