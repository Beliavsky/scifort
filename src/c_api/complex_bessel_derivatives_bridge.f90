! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_complex_bessel_derivatives_bridge
    !! Transport existing scalar numerical APIs into checked scalar/bulk calls.
    use scifort_kinds, only : dp
    use scifort_bessel_complex, only : &
        native_jvp => jvp_complex, native_yvp => yvp_complex, &
        native_ivp => ivp_complex, native_kvp => kvp_complex
    implicit none
    private
    public :: values_jvp_array
    public :: values_yvp_array
    public :: values_ivp_array
    public :: values_kvp_array
contains

    pure subroutine values_jvp_array(v, z, n, value, status)
        !! Evaluate jvp complex values in paired arrays.
        !! @dimension count = size(z)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        real(dp), intent(in) :: v(:) !! shape (count); real Bessel order
        complex(dp), intent(in) :: z(:) !! shape (count); evaluation argument
        integer, intent(in) :: n !! derivative order; negative gives NaN; huge(n) is rejected
        complex(dp), intent(out) :: value(:) !! shape (count); derivative values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(v) /= size(z)) return
        if (size(value) /= size(z)) return
        if (n == huge(n)) return
        value = native_jvp(v, z, n)
        status = 0
    end subroutine values_jvp_array

    pure subroutine values_yvp_array(v, z, n, value, status)
        !! Evaluate yvp complex values in paired arrays.
        !! @dimension count = size(z)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        real(dp), intent(in) :: v(:) !! shape (count); real Bessel order
        complex(dp), intent(in) :: z(:) !! shape (count); evaluation argument
        integer, intent(in) :: n !! derivative order; negative gives NaN; huge(n) is rejected
        complex(dp), intent(out) :: value(:) !! shape (count); derivative values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(v) /= size(z)) return
        if (size(value) /= size(z)) return
        if (n == huge(n)) return
        value = native_yvp(v, z, n)
        status = 0
    end subroutine values_yvp_array

    pure subroutine values_ivp_array(v, z, n, value, status)
        !! Evaluate ivp complex values in paired arrays.
        !! @dimension count = size(z)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        real(dp), intent(in) :: v(:) !! shape (count); real Bessel order
        complex(dp), intent(in) :: z(:) !! shape (count); evaluation argument
        integer, intent(in) :: n !! derivative order; negative gives NaN; huge(n) is rejected
        complex(dp), intent(out) :: value(:) !! shape (count); derivative values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(v) /= size(z)) return
        if (size(value) /= size(z)) return
        if (n == huge(n)) return
        value = native_ivp(v, z, n)
        status = 0
    end subroutine values_ivp_array

    pure subroutine values_kvp_array(v, z, n, value, status)
        !! Evaluate kvp complex values in paired arrays.
        !! @dimension count = size(z)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        real(dp), intent(in) :: v(:) !! shape (count); real Bessel order
        complex(dp), intent(in) :: z(:) !! shape (count); evaluation argument
        integer, intent(in) :: n !! derivative order; negative gives NaN; huge(n) is rejected
        complex(dp), intent(out) :: value(:) !! shape (count); derivative values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(v) /= size(z)) return
        if (size(value) /= size(z)) return
        if (n == huge(n)) return
        value = native_kvp(v, z, n)
        status = 0
    end subroutine values_kvp_array

end module scifort_complex_bessel_derivatives_bridge
