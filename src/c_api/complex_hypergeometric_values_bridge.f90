! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_complex_hypergeometric_values_bridge
    !! Checked transport for existing special-function values and sequences.
    use scifort_kinds, only : dp
    use scifort_hypergeometric, only : &
        native_hyp0f1 => hyp0f1, &
        native_hyp1f1 => hyp1f1, &
        native_hyp2f1 => hyp2f1
    implicit none
    private
    public :: values_hyp0f1
    public :: values_hyp0f1_array
    public :: values_hyp1f1
    public :: values_hyp1f1_array
    public :: values_hyp2f1
    public :: values_hyp2f1_array
contains

    pure subroutine values_hyp0f1(v, z, value, status)
        !! Evaluate existing hyp0f1 without numerical changes.
        !! @dimension one = size(z)
        !! @require one >= 1
        real(dp), intent(in) :: v !! real denominator parameter
        complex(dp), intent(in) :: z(:) !! shape (one); complex evaluation argument; one = 1
        complex(dp), intent(out) :: value(:) !! shape (one); complex hypergeometric value
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/order; native NaNs retained

        status = 1
        if (size(z) /= 1 .or. size(value) /= 1) return
        value(1) = native_hyp0f1(v, z(1))
        status = 0
    end subroutine values_hyp0f1

    pure subroutine values_hyp0f1_array(v, z, value, status)
        !! Evaluate existing hyp0f1 on paired arrays.
        !! @dimension count = size(v)
        !! @require count >= 0
        real(dp), intent(in) :: v(:) !! shape (count); real denominator parameter
        complex(dp), intent(in) :: z(:) !! shape (count); complex evaluation argument
        complex(dp), intent(out) :: value(:) !! shape (count); complex hypergeometric value
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/order; native NaNs retained
        integer :: i

        status = 1
        if (size(z) /= size(v)) return
        if (size(value) /= size(v)) return
        do i = 1, size(v)
            value(i) = native_hyp0f1(v(i), z(i))
        end do
        status = 0
    end subroutine values_hyp0f1_array

    pure subroutine values_hyp1f1(a, b, z, value, status)
        !! Evaluate existing hyp1f1 without numerical changes.
        !! @dimension one = size(z)
        !! @require one >= 1
        real(dp), intent(in) :: a !! real numerator parameter
        real(dp), intent(in) :: b !! real denominator parameter
        complex(dp), intent(in) :: z(:) !! shape (one); complex evaluation argument; one = 1
        complex(dp), intent(out) :: value(:) !! shape (one); complex hypergeometric value
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/order; native NaNs retained

        status = 1
        if (size(z) /= 1 .or. size(value) /= 1) return
        value(1) = native_hyp1f1(a, b, z(1))
        status = 0
    end subroutine values_hyp1f1

    pure subroutine values_hyp1f1_array(a, b, z, value, status)
        !! Evaluate existing hyp1f1 on paired arrays.
        !! @dimension count = size(a)
        !! @require count >= 0
        real(dp), intent(in) :: a(:) !! shape (count); real numerator parameter
        real(dp), intent(in) :: b(:) !! shape (count); real denominator parameter
        complex(dp), intent(in) :: z(:) !! shape (count); complex evaluation argument
        complex(dp), intent(out) :: value(:) !! shape (count); complex hypergeometric value
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/order; native NaNs retained
        integer :: i

        status = 1
        if (size(b) /= size(a)) return
        if (size(z) /= size(a)) return
        if (size(value) /= size(a)) return
        do i = 1, size(a)
            value(i) = native_hyp1f1(a(i), b(i), z(i))
        end do
        status = 0
    end subroutine values_hyp1f1_array

    pure subroutine values_hyp2f1(a, b, c, z, value, status)
        !! Evaluate existing hyp2f1 without numerical changes.
        !! @dimension one = size(z)
        !! @require one >= 1
        real(dp), intent(in) :: a !! real numerator parameter
        real(dp), intent(in) :: b !! second real numerator parameter
        real(dp), intent(in) :: c !! real denominator parameter
        complex(dp), intent(in) :: z(:) !! shape (one); complex evaluation argument; one = 1
        complex(dp), intent(out) :: value(:) !! shape (one); complex hypergeometric value
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/order; native NaNs retained

        status = 1
        if (size(z) /= 1 .or. size(value) /= 1) return
        value(1) = native_hyp2f1(a, b, c, z(1))
        status = 0
    end subroutine values_hyp2f1

    pure subroutine values_hyp2f1_array(a, b, c, z, value, status)
        !! Evaluate existing hyp2f1 on paired arrays.
        !! @dimension count = size(a)
        !! @require count >= 0
        real(dp), intent(in) :: a(:) !! shape (count); real numerator parameter
        real(dp), intent(in) :: b(:) !! shape (count); second real numerator parameter
        real(dp), intent(in) :: c(:) !! shape (count); real denominator parameter
        complex(dp), intent(in) :: z(:) !! shape (count); complex evaluation argument
        complex(dp), intent(out) :: value(:) !! shape (count); complex hypergeometric value
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/order; native NaNs retained
        integer :: i

        status = 1
        if (size(b) /= size(a)) return
        if (size(c) /= size(a)) return
        if (size(z) /= size(a)) return
        if (size(value) /= size(a)) return
        do i = 1, size(a)
            value(i) = native_hyp2f1(a(i), b(i), c(i), z(i))
        end do
        status = 0
    end subroutine values_hyp2f1_array

end module scifort_complex_hypergeometric_values_bridge
