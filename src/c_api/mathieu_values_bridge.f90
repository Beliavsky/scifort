! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_mathieu_values_bridge
    !! Checked values, roots and coefficient transport without new numerical algorithms.
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_mathieu, only : &
        native_mathieu_a => mathieu_a, &
        native_mathieu_b => mathieu_b, &
        native_mathieu_cem => mathieu_cem, &
        native_mathieu_sem => mathieu_sem, &
        native_mathieu_modcem1 => mathieu_modcem1, &
        native_mathieu_modcem2 => mathieu_modcem2, &
        native_mathieu_modsem1 => mathieu_modsem1, &
        native_mathieu_modsem2 => mathieu_modsem2, &
        native_mathieu_even_coef => mathieu_even_coef, &
        native_mathieu_odd_coef => mathieu_odd_coef
    implicit none
    private
    public :: values_mathieu_a
    public :: values_mathieu_a_array
    public :: values_mathieu_b
    public :: values_mathieu_b_array
    public :: values_mathieu_cem
    public :: values_mathieu_cem_array
    public :: values_mathieu_sem
    public :: values_mathieu_sem_array
    public :: values_mathieu_modcem1
    public :: values_mathieu_modcem1_array
    public :: values_mathieu_modcem2
    public :: values_mathieu_modcem2_array
    public :: values_mathieu_modsem1
    public :: values_mathieu_modsem1_array
    public :: values_mathieu_modsem2
    public :: values_mathieu_modsem2_array
    public :: values_mathieu_even_coef
    public :: values_mathieu_odd_coef
contains

    pure subroutine values_mathieu_a(m, q, value, status)
        !! Evaluate existing mathieu_a with checked output storage.
        integer, intent(in) :: m !! integer order; ABI range -1073741823..1073741823
        real(dp), intent(in) :: q !! Mathieu parameter; finite abs(q) <= 13456 for this ABI
        real(dp), intent(out) :: value !! native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        if (m < -1073741823 .or. m > 1073741823) return
        if (ieee_is_finite(q)) then
            if (abs(q) > 13456.0_dp) return
        end if
        value = native_mathieu_a(m, q)
        status = 0
    end subroutine values_mathieu_a

    pure subroutine values_mathieu_a_array(m, q, value, status)
        !! Evaluate existing mathieu_a on paired arrays.
        !! @dimension count = size(m)
        !! @require count >= 0
        integer, intent(in) :: m(:) !! shape (count); integer order; ABI range -1073741823..1073741823
        real(dp), intent(in) :: q(:) !! shape (count); Mathieu parameter; finite abs(q) <= 13456 for this ABI
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained
        integer :: i

        status = 1
        if (size(q) /= size(m)) return
        if (size(value) /= size(m)) return
        if (any(m < -1073741823) .or. any(m > 1073741823)) return
        do i = 1, size(q)
            if (ieee_is_finite(q(i))) then
                if (abs(q(i)) > 13456.0_dp) return
            end if
        end do
        do i = 1, size(m)
            value(i) = native_mathieu_a(m(i), q(i))
        end do
        status = 0
    end subroutine values_mathieu_a_array

    pure subroutine values_mathieu_b(m, q, value, status)
        !! Evaluate existing mathieu_b with checked output storage.
        integer, intent(in) :: m !! integer order; ABI range -1073741823..1073741823
        real(dp), intent(in) :: q !! Mathieu parameter; finite abs(q) <= 13456 for this ABI
        real(dp), intent(out) :: value !! native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        if (m < -1073741823 .or. m > 1073741823) return
        if (ieee_is_finite(q)) then
            if (abs(q) > 13456.0_dp) return
        end if
        value = native_mathieu_b(m, q)
        status = 0
    end subroutine values_mathieu_b

    pure subroutine values_mathieu_b_array(m, q, value, status)
        !! Evaluate existing mathieu_b on paired arrays.
        !! @dimension count = size(m)
        !! @require count >= 0
        integer, intent(in) :: m(:) !! shape (count); integer order; ABI range -1073741823..1073741823
        real(dp), intent(in) :: q(:) !! shape (count); Mathieu parameter; finite abs(q) <= 13456 for this ABI
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained
        integer :: i

        status = 1
        if (size(q) /= size(m)) return
        if (size(value) /= size(m)) return
        if (any(m < -1073741823) .or. any(m > 1073741823)) return
        do i = 1, size(q)
            if (ieee_is_finite(q(i))) then
                if (abs(q(i)) > 13456.0_dp) return
            end if
        end do
        do i = 1, size(m)
            value(i) = native_mathieu_b(m(i), q(i))
        end do
        status = 0
    end subroutine values_mathieu_b_array

    pure subroutine values_mathieu_cem(m, q, x, value, derivative, status)
        !! Evaluate existing mathieu_cem with checked output storage.
        integer, intent(in) :: m !! integer order; ABI range -1073741823..1073741823
        real(dp), intent(in) :: q !! Mathieu parameter; finite abs(q) <= 13456 for this ABI
        real(dp), intent(in) :: x !! angular coordinate in degrees; derivative uses radians
        real(dp), intent(out) :: value !! native function value
        real(dp), intent(out) :: derivative !! first derivative in the native coordinate
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        if (m < -1073741823 .or. m > 1073741823) return
        if (ieee_is_finite(q)) then
            if (abs(q) > 13456.0_dp) return
        end if
        call native_mathieu_cem(m, q, x, value, derivative)
        status = 0
    end subroutine values_mathieu_cem

    pure subroutine values_mathieu_cem_array(m, q, x, value, derivative, status)
        !! Evaluate existing mathieu_cem on paired arrays.
        !! @dimension count = size(m)
        !! @require count >= 0
        integer, intent(in) :: m(:) !! shape (count); integer order; ABI range -1073741823..1073741823
        real(dp), intent(in) :: q(:) !! shape (count); Mathieu parameter; finite abs(q) <= 13456 for this ABI
        real(dp), intent(in) :: x(:) !! shape (count); angular coordinate in degrees; derivative uses radians
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        real(dp), intent(out) :: derivative(:) !! shape (count); first derivative in the native coordinate
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained
        integer :: i

        status = 1
        if (size(q) /= size(m)) return
        if (size(x) /= size(m)) return
        if (size(value) /= size(m)) return
        if (size(derivative) /= size(m)) return
        if (any(m < -1073741823) .or. any(m > 1073741823)) return
        do i = 1, size(q)
            if (ieee_is_finite(q(i))) then
                if (abs(q(i)) > 13456.0_dp) return
            end if
        end do
        do i = 1, size(m)
            call native_mathieu_cem(m(i), q(i), x(i), value(i), derivative(i))
        end do
        status = 0
    end subroutine values_mathieu_cem_array

    pure subroutine values_mathieu_sem(m, q, x, value, derivative, status)
        !! Evaluate existing mathieu_sem with checked output storage.
        integer, intent(in) :: m !! integer order; ABI range -1073741823..1073741823
        real(dp), intent(in) :: q !! Mathieu parameter; finite abs(q) <= 13456 for this ABI
        real(dp), intent(in) :: x !! angular coordinate in degrees; derivative uses radians
        real(dp), intent(out) :: value !! native function value
        real(dp), intent(out) :: derivative !! first derivative in the native coordinate
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        if (m < -1073741823 .or. m > 1073741823) return
        if (ieee_is_finite(q)) then
            if (abs(q) > 13456.0_dp) return
        end if
        call native_mathieu_sem(m, q, x, value, derivative)
        status = 0
    end subroutine values_mathieu_sem

    pure subroutine values_mathieu_sem_array(m, q, x, value, derivative, status)
        !! Evaluate existing mathieu_sem on paired arrays.
        !! @dimension count = size(m)
        !! @require count >= 0
        integer, intent(in) :: m(:) !! shape (count); integer order; ABI range -1073741823..1073741823
        real(dp), intent(in) :: q(:) !! shape (count); Mathieu parameter; finite abs(q) <= 13456 for this ABI
        real(dp), intent(in) :: x(:) !! shape (count); angular coordinate in degrees; derivative uses radians
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        real(dp), intent(out) :: derivative(:) !! shape (count); first derivative in the native coordinate
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained
        integer :: i

        status = 1
        if (size(q) /= size(m)) return
        if (size(x) /= size(m)) return
        if (size(value) /= size(m)) return
        if (size(derivative) /= size(m)) return
        if (any(m < -1073741823) .or. any(m > 1073741823)) return
        do i = 1, size(q)
            if (ieee_is_finite(q(i))) then
                if (abs(q(i)) > 13456.0_dp) return
            end if
        end do
        do i = 1, size(m)
            call native_mathieu_sem(m(i), q(i), x(i), value(i), derivative(i))
        end do
        status = 0
    end subroutine values_mathieu_sem_array

    pure subroutine values_mathieu_modcem1(m, q, x, value, derivative, status)
        !! Evaluate existing mathieu_modcem1 with checked output storage.
        integer, intent(in) :: m !! integer order; ABI range -1073741823..1073741823
        real(dp), intent(in) :: q !! Mathieu parameter; finite abs(q) <= 13456 for this ABI
        real(dp), intent(in) :: x !! radial coordinate in radians
        real(dp), intent(out) :: value !! native function value
        real(dp), intent(out) :: derivative !! first derivative in the native coordinate
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        if (m < -1073741823 .or. m > 1073741823) return
        if (ieee_is_finite(q)) then
            if (abs(q) > 13456.0_dp) return
        end if
        call native_mathieu_modcem1(m, q, x, value, derivative)
        status = 0
    end subroutine values_mathieu_modcem1

    pure subroutine values_mathieu_modcem1_array(m, q, x, value, derivative, status)
        !! Evaluate existing mathieu_modcem1 on paired arrays.
        !! @dimension count = size(m)
        !! @require count >= 0
        integer, intent(in) :: m(:) !! shape (count); integer order; ABI range -1073741823..1073741823
        real(dp), intent(in) :: q(:) !! shape (count); Mathieu parameter; finite abs(q) <= 13456 for this ABI
        real(dp), intent(in) :: x(:) !! shape (count); radial coordinate in radians
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        real(dp), intent(out) :: derivative(:) !! shape (count); first derivative in the native coordinate
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained
        integer :: i

        status = 1
        if (size(q) /= size(m)) return
        if (size(x) /= size(m)) return
        if (size(value) /= size(m)) return
        if (size(derivative) /= size(m)) return
        if (any(m < -1073741823) .or. any(m > 1073741823)) return
        do i = 1, size(q)
            if (ieee_is_finite(q(i))) then
                if (abs(q(i)) > 13456.0_dp) return
            end if
        end do
        do i = 1, size(m)
            call native_mathieu_modcem1(m(i), q(i), x(i), value(i), derivative(i))
        end do
        status = 0
    end subroutine values_mathieu_modcem1_array

    pure subroutine values_mathieu_modcem2(m, q, x, value, derivative, status)
        !! Evaluate existing mathieu_modcem2 with checked output storage.
        integer, intent(in) :: m !! integer order; ABI range -1073741823..1073741823
        real(dp), intent(in) :: q !! Mathieu parameter; finite abs(q) <= 13456 for this ABI
        real(dp), intent(in) :: x !! radial coordinate in radians
        real(dp), intent(out) :: value !! native function value
        real(dp), intent(out) :: derivative !! first derivative in the native coordinate
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        if (m < -1073741823 .or. m > 1073741823) return
        if (ieee_is_finite(q)) then
            if (abs(q) > 13456.0_dp) return
        end if
        call native_mathieu_modcem2(m, q, x, value, derivative)
        status = 0
    end subroutine values_mathieu_modcem2

    pure subroutine values_mathieu_modcem2_array(m, q, x, value, derivative, status)
        !! Evaluate existing mathieu_modcem2 on paired arrays.
        !! @dimension count = size(m)
        !! @require count >= 0
        integer, intent(in) :: m(:) !! shape (count); integer order; ABI range -1073741823..1073741823
        real(dp), intent(in) :: q(:) !! shape (count); Mathieu parameter; finite abs(q) <= 13456 for this ABI
        real(dp), intent(in) :: x(:) !! shape (count); radial coordinate in radians
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        real(dp), intent(out) :: derivative(:) !! shape (count); first derivative in the native coordinate
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained
        integer :: i

        status = 1
        if (size(q) /= size(m)) return
        if (size(x) /= size(m)) return
        if (size(value) /= size(m)) return
        if (size(derivative) /= size(m)) return
        if (any(m < -1073741823) .or. any(m > 1073741823)) return
        do i = 1, size(q)
            if (ieee_is_finite(q(i))) then
                if (abs(q(i)) > 13456.0_dp) return
            end if
        end do
        do i = 1, size(m)
            call native_mathieu_modcem2(m(i), q(i), x(i), value(i), derivative(i))
        end do
        status = 0
    end subroutine values_mathieu_modcem2_array

    pure subroutine values_mathieu_modsem1(m, q, x, value, derivative, status)
        !! Evaluate existing mathieu_modsem1 with checked output storage.
        integer, intent(in) :: m !! integer order; ABI range -1073741823..1073741823
        real(dp), intent(in) :: q !! Mathieu parameter; finite abs(q) <= 13456 for this ABI
        real(dp), intent(in) :: x !! radial coordinate in radians
        real(dp), intent(out) :: value !! native function value
        real(dp), intent(out) :: derivative !! first derivative in the native coordinate
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        if (m < -1073741823 .or. m > 1073741823) return
        if (ieee_is_finite(q)) then
            if (abs(q) > 13456.0_dp) return
        end if
        call native_mathieu_modsem1(m, q, x, value, derivative)
        status = 0
    end subroutine values_mathieu_modsem1

    pure subroutine values_mathieu_modsem1_array(m, q, x, value, derivative, status)
        !! Evaluate existing mathieu_modsem1 on paired arrays.
        !! @dimension count = size(m)
        !! @require count >= 0
        integer, intent(in) :: m(:) !! shape (count); integer order; ABI range -1073741823..1073741823
        real(dp), intent(in) :: q(:) !! shape (count); Mathieu parameter; finite abs(q) <= 13456 for this ABI
        real(dp), intent(in) :: x(:) !! shape (count); radial coordinate in radians
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        real(dp), intent(out) :: derivative(:) !! shape (count); first derivative in the native coordinate
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained
        integer :: i

        status = 1
        if (size(q) /= size(m)) return
        if (size(x) /= size(m)) return
        if (size(value) /= size(m)) return
        if (size(derivative) /= size(m)) return
        if (any(m < -1073741823) .or. any(m > 1073741823)) return
        do i = 1, size(q)
            if (ieee_is_finite(q(i))) then
                if (abs(q(i)) > 13456.0_dp) return
            end if
        end do
        do i = 1, size(m)
            call native_mathieu_modsem1(m(i), q(i), x(i), value(i), derivative(i))
        end do
        status = 0
    end subroutine values_mathieu_modsem1_array

    pure subroutine values_mathieu_modsem2(m, q, x, value, derivative, status)
        !! Evaluate existing mathieu_modsem2 with checked output storage.
        integer, intent(in) :: m !! integer order; ABI range -1073741823..1073741823
        real(dp), intent(in) :: q !! Mathieu parameter; finite abs(q) <= 13456 for this ABI
        real(dp), intent(in) :: x !! radial coordinate in radians
        real(dp), intent(out) :: value !! native function value
        real(dp), intent(out) :: derivative !! first derivative in the native coordinate
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        if (m < -1073741823 .or. m > 1073741823) return
        if (ieee_is_finite(q)) then
            if (abs(q) > 13456.0_dp) return
        end if
        call native_mathieu_modsem2(m, q, x, value, derivative)
        status = 0
    end subroutine values_mathieu_modsem2

    pure subroutine values_mathieu_modsem2_array(m, q, x, value, derivative, status)
        !! Evaluate existing mathieu_modsem2 on paired arrays.
        !! @dimension count = size(m)
        !! @require count >= 0
        integer, intent(in) :: m(:) !! shape (count); integer order; ABI range -1073741823..1073741823
        real(dp), intent(in) :: q(:) !! shape (count); Mathieu parameter; finite abs(q) <= 13456 for this ABI
        real(dp), intent(in) :: x(:) !! shape (count); radial coordinate in radians
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        real(dp), intent(out) :: derivative(:) !! shape (count); first derivative in the native coordinate
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained
        integer :: i

        status = 1
        if (size(q) /= size(m)) return
        if (size(x) /= size(m)) return
        if (size(value) /= size(m)) return
        if (size(derivative) /= size(m)) return
        if (any(m < -1073741823) .or. any(m > 1073741823)) return
        do i = 1, size(q)
            if (ieee_is_finite(q(i))) then
                if (abs(q(i)) > 13456.0_dp) return
            end if
        end do
        do i = 1, size(m)
            call native_mathieu_modsem2(m(i), q(i), x(i), value(i), derivative(i))
        end do
        status = 0
    end subroutine values_mathieu_modsem2_array

    pure subroutine values_mathieu_even_coef(m, q, coeff, n_coeff, status)
        !! Evaluate existing mathieu_even_coef with checked output storage.
        !! capacity >= n_coeff on success; unused coefficient capacity is zero-filled.
        !! Status 3 reports insufficient capacity and sets n_coeff to the required length.
        !! @dimension capacity = size(coeff)
        !! @require capacity >= 0
        integer, intent(in) :: m !! integer order; ABI range -1073741823..1073741823
        real(dp), intent(in) :: q !! Mathieu parameter; finite abs(q) <= 13456 for this ABI
        real(dp), intent(out) :: coeff(:) !! shape (capacity); normalized Fourier coefficients in harmonic order
        integer, intent(out) :: n_coeff !! used or required coefficient count; zero on native failure
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained
        real(dp), allocatable :: native_coeff(:)

        status = 1
        n_coeff = 0
        if (m < -1073741823 .or. m > 1073741823) return
        if (ieee_is_finite(q)) then
            if (abs(q) > 13456.0_dp) return
        end if
        call native_mathieu_even_coef(m, q, native_coeff, status)
        if (status /= 0) return
        n_coeff = size(native_coeff)
        if (size(coeff) < n_coeff) then
            status = 3
            return
        end if
        coeff = 0.0_dp
        coeff(:n_coeff) = native_coeff
    end subroutine values_mathieu_even_coef

    pure subroutine values_mathieu_odd_coef(m, q, coeff, n_coeff, status)
        !! Evaluate existing mathieu_odd_coef with checked output storage.
        !! capacity >= n_coeff on success; unused coefficient capacity is zero-filled.
        !! Status 3 reports insufficient capacity and sets n_coeff to the required length.
        !! @dimension capacity = size(coeff)
        !! @require capacity >= 0
        integer, intent(in) :: m !! integer order; ABI range -1073741823..1073741823
        real(dp), intent(in) :: q !! Mathieu parameter; finite abs(q) <= 13456 for this ABI
        real(dp), intent(out) :: coeff(:) !! shape (capacity); normalized Fourier coefficients in harmonic order
        integer, intent(out) :: n_coeff !! used or required coefficient count; zero on native failure
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained
        real(dp), allocatable :: native_coeff(:)

        status = 1
        n_coeff = 0
        if (m < -1073741823 .or. m > 1073741823) return
        if (ieee_is_finite(q)) then
            if (abs(q) > 13456.0_dp) return
        end if
        call native_mathieu_odd_coef(m, q, native_coeff, status)
        if (status /= 0) return
        n_coeff = size(native_coeff)
        if (size(coeff) < n_coeff) then
            status = 3
            return
        end if
        coeff = 0.0_dp
        coeff(:n_coeff) = native_coeff
    end subroutine values_mathieu_odd_coef

end module scifort_mathieu_values_bridge
