! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_spence_values_bridge
    !! Transport existing elementary/Spence values without numerical changes.
    use scifort_kinds, only : dp
    use scifort_spence, only : native_spence => spence
    implicit none
    private
    public :: values_spence
    public :: values_spence_array
contains

    pure subroutine values_spence(x, value, status)
        !! Evaluate real Spence(x)=Li_2(1-x).
        real(dp), intent(in) :: x !! real Spence argument; finite and nonnegative for a finite result
        real(dp), intent(out) :: value !! native result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid transport shape

        status = 1
        value = native_spence(x)
        status = 0
    end subroutine values_spence

    pure subroutine values_spence_array(x, value, status)
        !! Evaluate real Spence(x)=Li_2(1-x).
        !! @dimension count = size(x)
        !! @require count >= 0
        real(dp), intent(in) :: x(:) !! shape (count); real Spence argument; finite and nonnegative for a finite result
        real(dp), intent(out) :: value(:) !! shape (count); native result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid transport shape
        integer :: i

        status = 1
        if (size(value) /= size(x)) return
        do i = 1, size(x)
            value(i) = native_spence(x(i))
        end do
        status = 0
    end subroutine values_spence_array

end module scifort_spence_values_bridge
