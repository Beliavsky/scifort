! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_hankel_values_bridge
    !! Checked paired-array transport for existing cylindrical special functions.
    use scifort_kinds, only : dp
    use scifort_hankel, only : native_hankel1 => hankel1
    use scifort_hankel, only : native_hankel1e => hankel1e
    use scifort_hankel, only : native_hankel2 => hankel2
    use scifort_hankel, only : native_hankel2e => hankel2e
    use scifort_hankel, only : native_h1vp => h1vp
    use scifort_hankel, only : native_h2vp => h2vp
    implicit none
    private
    public :: values_hankel1_array
    public :: values_hankel1e_array
    public :: values_hankel2_array
    public :: values_hankel2e_array
    public :: values_h1vp_array
    public :: values_h2vp_array
contains

    pure subroutine values_hankel1_array(v, x, value, status)
        !! Evaluate hankel1 real-argument values in paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        real(dp), intent(in) :: v(:) !! shape (count); real cylindrical-function orders
        real(dp), intent(in) :: x(:) !! shape (count); evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); complex function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(v) /= size(x)) return
        if (size(value) /= size(x)) return
        value = native_hankel1(v, x)
        status = 0
    end subroutine values_hankel1_array

    pure subroutine values_hankel1e_array(v, x, value, status)
        !! Evaluate hankel1e real-argument values in paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        real(dp), intent(in) :: v(:) !! shape (count); real cylindrical-function orders
        real(dp), intent(in) :: x(:) !! shape (count); evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); complex function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(v) /= size(x)) return
        if (size(value) /= size(x)) return
        value = native_hankel1e(v, x)
        status = 0
    end subroutine values_hankel1e_array

    pure subroutine values_hankel2_array(v, x, value, status)
        !! Evaluate hankel2 real-argument values in paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        real(dp), intent(in) :: v(:) !! shape (count); real cylindrical-function orders
        real(dp), intent(in) :: x(:) !! shape (count); evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); complex function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(v) /= size(x)) return
        if (size(value) /= size(x)) return
        value = native_hankel2(v, x)
        status = 0
    end subroutine values_hankel2_array

    pure subroutine values_hankel2e_array(v, x, value, status)
        !! Evaluate hankel2e real-argument values in paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        real(dp), intent(in) :: v(:) !! shape (count); real cylindrical-function orders
        real(dp), intent(in) :: x(:) !! shape (count); evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); complex function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(v) /= size(x)) return
        if (size(value) /= size(x)) return
        value = native_hankel2e(v, x)
        status = 0
    end subroutine values_hankel2e_array

    pure subroutine values_h1vp_array(v, x, n, value, status)
        !! Evaluate h1vp real-argument values in paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        real(dp), intent(in) :: v(:) !! shape (count); real cylindrical-function orders
        real(dp), intent(in) :: x(:) !! shape (count); evaluation arguments
        integer, intent(in) :: n !! derivative order; negative gives NaN; huge(n) rejected
        complex(dp), intent(out) :: value(:) !! shape (count); complex function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(v) /= size(x)) return
        if (size(value) /= size(x)) return
        if (n == huge(n)) return
        value = native_h1vp(v, x, n)
        status = 0
    end subroutine values_h1vp_array

    pure subroutine values_h2vp_array(v, x, n, value, status)
        !! Evaluate h2vp real-argument values in paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        real(dp), intent(in) :: v(:) !! shape (count); real cylindrical-function orders
        real(dp), intent(in) :: x(:) !! shape (count); evaluation arguments
        integer, intent(in) :: n !! derivative order; negative gives NaN; huge(n) rejected
        complex(dp), intent(out) :: value(:) !! shape (count); complex function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(v) /= size(x)) return
        if (size(value) /= size(x)) return
        if (n == huge(n)) return
        value = native_h2vp(v, x, n)
        status = 0
    end subroutine values_h2vp_array

end module scifort_hankel_values_bridge
