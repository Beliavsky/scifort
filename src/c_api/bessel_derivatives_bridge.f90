! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_bessel_derivatives_bridge
    !! Transport existing scalar numerical APIs into checked scalar/bulk calls.
    use scifort_kinds, only : dp
    use scifort_bessel_derivatives, only : &
        native_jvp => jvp, native_yvp => yvp, native_ivp => ivp, native_kvp => kvp
    implicit none
    private
    public :: values_jvp
    public :: values_jvp_array
    public :: values_yvp
    public :: values_yvp_array
    public :: values_ivp
    public :: values_ivp_array
    public :: values_kvp
    public :: values_kvp_array
contains

    pure subroutine values_jvp(v, x, n, value, status)
        !! Evaluate jvp real scalar values.
        real(dp), intent(in) :: v !! real Bessel order
        real(dp), intent(in) :: x !! evaluation argument
        integer, intent(in) :: n !! derivative order; negative gives NaN; huge(n) is rejected
        real(dp), intent(out) :: value !! derivative values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (n == huge(n)) return
        value = native_jvp(v, x, n)
        status = 0
    end subroutine values_jvp

    pure subroutine values_jvp_array(v, x, n, value, status)
        !! Evaluate jvp real values in paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        real(dp), intent(in) :: v(:) !! shape (count); real Bessel order
        real(dp), intent(in) :: x(:) !! shape (count); evaluation argument
        integer, intent(in) :: n !! derivative order; negative gives NaN; huge(n) is rejected
        real(dp), intent(out) :: value(:) !! shape (count); derivative values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(v) /= size(x)) return
        if (size(value) /= size(x)) return
        if (n == huge(n)) return
        value = native_jvp(v, x, n)
        status = 0
    end subroutine values_jvp_array

    pure subroutine values_yvp(v, x, n, value, status)
        !! Evaluate yvp real scalar values.
        real(dp), intent(in) :: v !! real Bessel order
        real(dp), intent(in) :: x !! evaluation argument
        integer, intent(in) :: n !! derivative order; negative gives NaN; huge(n) is rejected
        real(dp), intent(out) :: value !! derivative values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (n == huge(n)) return
        value = native_yvp(v, x, n)
        status = 0
    end subroutine values_yvp

    pure subroutine values_yvp_array(v, x, n, value, status)
        !! Evaluate yvp real values in paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        real(dp), intent(in) :: v(:) !! shape (count); real Bessel order
        real(dp), intent(in) :: x(:) !! shape (count); evaluation argument
        integer, intent(in) :: n !! derivative order; negative gives NaN; huge(n) is rejected
        real(dp), intent(out) :: value(:) !! shape (count); derivative values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(v) /= size(x)) return
        if (size(value) /= size(x)) return
        if (n == huge(n)) return
        value = native_yvp(v, x, n)
        status = 0
    end subroutine values_yvp_array

    pure subroutine values_ivp(v, x, n, value, status)
        !! Evaluate ivp real scalar values.
        real(dp), intent(in) :: v !! real Bessel order
        real(dp), intent(in) :: x !! evaluation argument
        integer, intent(in) :: n !! derivative order; negative gives NaN; huge(n) is rejected
        real(dp), intent(out) :: value !! derivative values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (n == huge(n)) return
        value = native_ivp(v, x, n)
        status = 0
    end subroutine values_ivp

    pure subroutine values_ivp_array(v, x, n, value, status)
        !! Evaluate ivp real values in paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        real(dp), intent(in) :: v(:) !! shape (count); real Bessel order
        real(dp), intent(in) :: x(:) !! shape (count); evaluation argument
        integer, intent(in) :: n !! derivative order; negative gives NaN; huge(n) is rejected
        real(dp), intent(out) :: value(:) !! shape (count); derivative values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(v) /= size(x)) return
        if (size(value) /= size(x)) return
        if (n == huge(n)) return
        value = native_ivp(v, x, n)
        status = 0
    end subroutine values_ivp_array

    pure subroutine values_kvp(v, x, n, value, status)
        !! Evaluate kvp real scalar values.
        real(dp), intent(in) :: v !! real Bessel order
        real(dp), intent(in) :: x !! evaluation argument
        integer, intent(in) :: n !! derivative order; negative gives NaN; huge(n) is rejected
        real(dp), intent(out) :: value !! derivative values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (n == huge(n)) return
        value = native_kvp(v, x, n)
        status = 0
    end subroutine values_kvp

    pure subroutine values_kvp_array(v, x, n, value, status)
        !! Evaluate kvp real values in paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        real(dp), intent(in) :: v(:) !! shape (count); real Bessel order
        real(dp), intent(in) :: x(:) !! shape (count); evaluation argument
        integer, intent(in) :: n !! derivative order; negative gives NaN; huge(n) is rejected
        real(dp), intent(out) :: value(:) !! shape (count); derivative values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(v) /= size(x)) return
        if (size(value) /= size(x)) return
        if (n == huge(n)) return
        value = native_kvp(v, x, n)
        status = 0
    end subroutine values_kvp_array

end module scifort_bessel_derivatives_bridge
