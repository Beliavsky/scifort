! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_complex_spherical_bessel_values_bridge
    !! Checked transport for existing spherical Bessel functions and first derivatives.
    use scifort_kinds, only : dp
    use scifort_spherical_bessel_complex, only : &
        native_spherical_jn => spherical_jn_complex
    use scifort_spherical_bessel_complex, only : &
        native_spherical_yn => spherical_yn_complex
    use scifort_spherical_bessel_complex, only : &
        native_spherical_in => spherical_in_complex
    use scifort_spherical_bessel_complex, only : &
        native_spherical_kn => spherical_kn_complex
    implicit none
    private
    public :: values_spherical_jn_array
    public :: values_spherical_yn_array
    public :: values_spherical_in_array
    public :: values_spherical_kn_array
contains

    pure subroutine values_spherical_jn_array(n, z, derivative, value, status)
        !! Evaluate spherical_jn complex paired arrays.
        !! @dimension count = size(z)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        integer, intent(in) :: n(:) !! shape (count); orders; negative gives NaN; <= 1073741823
        complex(dp), intent(in) :: z(:) !! shape (count); evaluation arguments
        logical, intent(in) :: derivative !! return first argument derivative when true
        complex(dp), intent(out) :: value(:) !! shape (count); function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe order

        status = 1
        if (size(n) /= size(z)) return
        if (size(value) /= size(z)) return
        if (any(n > 1073741823)) return
        value = native_spherical_jn(n, z, derivative)
        status = 0
    end subroutine values_spherical_jn_array

    pure subroutine values_spherical_yn_array(n, z, derivative, value, status)
        !! Evaluate spherical_yn complex paired arrays.
        !! @dimension count = size(z)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        integer, intent(in) :: n(:) !! shape (count); orders; negative gives NaN; <= 1073741823
        complex(dp), intent(in) :: z(:) !! shape (count); evaluation arguments
        logical, intent(in) :: derivative !! return first argument derivative when true
        complex(dp), intent(out) :: value(:) !! shape (count); function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe order

        status = 1
        if (size(n) /= size(z)) return
        if (size(value) /= size(z)) return
        if (any(n > 1073741823)) return
        value = native_spherical_yn(n, z, derivative)
        status = 0
    end subroutine values_spherical_yn_array

    pure subroutine values_spherical_in_array(n, z, derivative, value, status)
        !! Evaluate spherical_in complex paired arrays.
        !! @dimension count = size(z)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        integer, intent(in) :: n(:) !! shape (count); orders; negative gives NaN; <= 1073741823
        complex(dp), intent(in) :: z(:) !! shape (count); evaluation arguments
        logical, intent(in) :: derivative !! return first argument derivative when true
        complex(dp), intent(out) :: value(:) !! shape (count); function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe order

        status = 1
        if (size(n) /= size(z)) return
        if (size(value) /= size(z)) return
        if (any(n > 1073741823)) return
        value = native_spherical_in(n, z, derivative)
        status = 0
    end subroutine values_spherical_in_array

    pure subroutine values_spherical_kn_array(n, z, derivative, value, status)
        !! Evaluate spherical_kn complex paired arrays.
        !! @dimension count = size(z)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        integer, intent(in) :: n(:) !! shape (count); orders; negative gives NaN; <= 1073741823
        complex(dp), intent(in) :: z(:) !! shape (count); evaluation arguments
        logical, intent(in) :: derivative !! return first argument derivative when true
        complex(dp), intent(out) :: value(:) !! shape (count); function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe order

        status = 1
        if (size(n) /= size(z)) return
        if (size(value) /= size(z)) return
        if (any(n > 1073741823)) return
        value = native_spherical_kn(n, z, derivative)
        status = 0
    end subroutine values_spherical_kn_array

end module scifort_complex_spherical_bessel_values_bridge
