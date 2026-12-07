! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_complex_spence_values_bridge
    !! Transport existing elementary/Spence values without numerical changes.
    use scifort_kinds, only : dp
    use scifort_spence, only : native_spence => spence
    implicit none
    private
    public :: values_spence
    public :: values_spence_array
contains

    pure subroutine values_spence(z, value, status)
        !! Evaluate Spence(z)=Li_2(1-z), retaining native branch conventions.
        !! @dimension one = size(z)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        complex(dp), intent(in) :: z(:) !! shape (one); complex evaluation argument; see the method definition and branch rules
        complex(dp), intent(out) :: value(:) !! shape (one); native result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid transport shape

        status = 1
        if (size(z) /= 1) return
        if (size(value) /= 1) return
        value(1) = native_spence(z(1))
        status = 0
    end subroutine values_spence

    pure subroutine values_spence_array(z, value, status)
        !! Evaluate Spence(z)=Li_2(1-z), retaining native branch conventions.
        !! @dimension count = size(z)
        !! @require count >= 0
        complex(dp), intent(in) :: z(:) !! shape (count); complex evaluation argument; see the method definition and branch rules
        complex(dp), intent(out) :: value(:) !! shape (count); native result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid transport shape
        integer :: i

        status = 1
        if (size(value) /= size(z)) return
        do i = 1, size(z)
            value(i) = native_spence(z(i))
        end do
        status = 0
    end subroutine values_spence_array

end module scifort_complex_spence_values_bridge
