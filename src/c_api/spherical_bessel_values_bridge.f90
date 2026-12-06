! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_spherical_bessel_values_bridge
    !! Checked transport for existing spherical Bessel functions and first derivatives.
    use scifort_kinds, only : dp
    use scifort_spherical_bessel, only : &
        native_spherical_jn => spherical_jn
    use scifort_spherical_bessel, only : &
        native_spherical_yn => spherical_yn
    use scifort_spherical_bessel, only : &
        native_spherical_in => spherical_in
    use scifort_spherical_bessel, only : &
        native_spherical_kn => spherical_kn
    implicit none
    private
    public :: values_spherical_jn
    public :: values_spherical_jn_array
    public :: values_spherical_yn
    public :: values_spherical_yn_array
    public :: values_spherical_in
    public :: values_spherical_in_array
    public :: values_spherical_kn
    public :: values_spherical_kn_array
contains

    pure subroutine values_spherical_jn(n, x, derivative, value, status)
        !! Evaluate spherical_jn real scalar value.
        integer, intent(in) :: n !! orders; negative gives NaN; <= 1073741823
        real(dp), intent(in) :: x !! evaluation arguments
        logical, intent(in) :: derivative !! return first argument derivative when true
        real(dp), intent(out) :: value !! function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe order

        status = 1
        if (n > 1073741823) return
        value = native_spherical_jn(n, x, derivative)
        status = 0
    end subroutine values_spherical_jn

    pure subroutine values_spherical_jn_array(n, x, derivative, value, status)
        !! Evaluate spherical_jn real paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        integer, intent(in) :: n(:) !! shape (count); orders; negative gives NaN; <= 1073741823
        real(dp), intent(in) :: x(:) !! shape (count); evaluation arguments
        logical, intent(in) :: derivative !! return first argument derivative when true
        real(dp), intent(out) :: value(:) !! shape (count); function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe order

        status = 1
        if (size(n) /= size(x)) return
        if (size(value) /= size(x)) return
        if (any(n > 1073741823)) return
        value = native_spherical_jn(n, x, derivative)
        status = 0
    end subroutine values_spherical_jn_array

    pure subroutine values_spherical_yn(n, x, derivative, value, status)
        !! Evaluate spherical_yn real scalar value.
        integer, intent(in) :: n !! orders; negative gives NaN; <= 1073741823
        real(dp), intent(in) :: x !! evaluation arguments
        logical, intent(in) :: derivative !! return first argument derivative when true
        real(dp), intent(out) :: value !! function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe order

        status = 1
        if (n > 1073741823) return
        value = native_spherical_yn(n, x, derivative)
        status = 0
    end subroutine values_spherical_yn

    pure subroutine values_spherical_yn_array(n, x, derivative, value, status)
        !! Evaluate spherical_yn real paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        integer, intent(in) :: n(:) !! shape (count); orders; negative gives NaN; <= 1073741823
        real(dp), intent(in) :: x(:) !! shape (count); evaluation arguments
        logical, intent(in) :: derivative !! return first argument derivative when true
        real(dp), intent(out) :: value(:) !! shape (count); function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe order

        status = 1
        if (size(n) /= size(x)) return
        if (size(value) /= size(x)) return
        if (any(n > 1073741823)) return
        value = native_spherical_yn(n, x, derivative)
        status = 0
    end subroutine values_spherical_yn_array

    pure subroutine values_spherical_in(n, x, derivative, value, status)
        !! Evaluate spherical_in real scalar value.
        integer, intent(in) :: n !! orders; negative gives NaN; <= 1073741823
        real(dp), intent(in) :: x !! evaluation arguments
        logical, intent(in) :: derivative !! return first argument derivative when true
        real(dp), intent(out) :: value !! function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe order

        status = 1
        if (n > 1073741823) return
        value = native_spherical_in(n, x, derivative)
        status = 0
    end subroutine values_spherical_in

    pure subroutine values_spherical_in_array(n, x, derivative, value, status)
        !! Evaluate spherical_in real paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        integer, intent(in) :: n(:) !! shape (count); orders; negative gives NaN; <= 1073741823
        real(dp), intent(in) :: x(:) !! shape (count); evaluation arguments
        logical, intent(in) :: derivative !! return first argument derivative when true
        real(dp), intent(out) :: value(:) !! shape (count); function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe order

        status = 1
        if (size(n) /= size(x)) return
        if (size(value) /= size(x)) return
        if (any(n > 1073741823)) return
        value = native_spherical_in(n, x, derivative)
        status = 0
    end subroutine values_spherical_in_array

    pure subroutine values_spherical_kn(n, x, derivative, value, status)
        !! Evaluate spherical_kn real scalar value.
        integer, intent(in) :: n !! orders; negative gives NaN; <= 1073741823
        real(dp), intent(in) :: x !! evaluation arguments
        logical, intent(in) :: derivative !! return first argument derivative when true
        real(dp), intent(out) :: value !! function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe order

        status = 1
        if (n > 1073741823) return
        value = native_spherical_kn(n, x, derivative)
        status = 0
    end subroutine values_spherical_kn

    pure subroutine values_spherical_kn_array(n, x, derivative, value, status)
        !! Evaluate spherical_kn real paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        integer, intent(in) :: n(:) !! shape (count); orders; negative gives NaN; <= 1073741823
        real(dp), intent(in) :: x(:) !! shape (count); evaluation arguments
        logical, intent(in) :: derivative !! return first argument derivative when true
        real(dp), intent(out) :: value(:) !! shape (count); function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe order

        status = 1
        if (size(n) /= size(x)) return
        if (size(value) /= size(x)) return
        if (any(n > 1073741823)) return
        value = native_spherical_kn(n, x, derivative)
        status = 0
    end subroutine values_spherical_kn_array

end module scifort_spherical_bessel_values_bridge
