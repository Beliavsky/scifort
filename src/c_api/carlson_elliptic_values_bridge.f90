! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_carlson_elliptic_values_bridge
    !! Checked scalar and paired-array transport for existing elliptic functions.
    use scifort_kinds, only : dp
    use scifort_carlson_elliptic, only : &
        native_elliprc => elliprc, &
        native_elliprf => elliprf, &
        native_elliprd => elliprd, &
        native_elliprg => elliprg, &
        native_elliprj => elliprj
    implicit none
    private
    public :: values_elliprc
    public :: values_elliprc_array
    public :: values_elliprf
    public :: values_elliprf_array
    public :: values_elliprd
    public :: values_elliprd_array
    public :: values_elliprg
    public :: values_elliprg_array
    public :: values_elliprj
    public :: values_elliprj_array
contains

    pure subroutine values_elliprc(x, y, value, status)
        !! Evaluate elliprc real scalar values.
        real(dp), intent(in) :: x !! first Carlson argument; native domain applies
        real(dp), intent(in) :: y !! second Carlson argument; native domain applies
        real(dp), intent(out) :: value !! elliptic integral value; native special values retained
        integer, intent(out) :: status !! 0 valid call; 1 mismatched lengths

        value = native_elliprc(x, y)
        status = 0
    end subroutine values_elliprc

    pure subroutine values_elliprc_array(x, y, value, status)
        !! Evaluate elliprc real paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays require shape (count); mismatch gives status 1 before evaluation.
        real(dp), intent(in) :: x(:) !! shape (count); first Carlson argument; native domain applies
        real(dp), intent(in) :: y(:) !! shape (count); second Carlson argument; native domain applies
        real(dp), intent(out) :: value(:) !! shape (count); elliptic integral value; native special values retained
        integer, intent(out) :: status !! 0 valid call; 1 mismatched lengths

        status = 1
        if (size(y) /= size(x)) return
        if (size(value) /= size(x)) return
        value = native_elliprc(x, y)
        status = 0
    end subroutine values_elliprc_array

    pure subroutine values_elliprf(x, y, z, value, status)
        !! Evaluate elliprf real scalar values.
        real(dp), intent(in) :: x !! first Carlson argument; native domain applies
        real(dp), intent(in) :: y !! second Carlson argument; native domain applies
        real(dp), intent(in) :: z !! third Carlson argument; native domain applies
        real(dp), intent(out) :: value !! elliptic integral value; native special values retained
        integer, intent(out) :: status !! 0 valid call; 1 mismatched lengths

        value = native_elliprf(x, y, z)
        status = 0
    end subroutine values_elliprf

    pure subroutine values_elliprf_array(x, y, z, value, status)
        !! Evaluate elliprf real paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays require shape (count); mismatch gives status 1 before evaluation.
        real(dp), intent(in) :: x(:) !! shape (count); first Carlson argument; native domain applies
        real(dp), intent(in) :: y(:) !! shape (count); second Carlson argument; native domain applies
        real(dp), intent(in) :: z(:) !! shape (count); third Carlson argument; native domain applies
        real(dp), intent(out) :: value(:) !! shape (count); elliptic integral value; native special values retained
        integer, intent(out) :: status !! 0 valid call; 1 mismatched lengths

        status = 1
        if (size(y) /= size(x)) return
        if (size(z) /= size(x)) return
        if (size(value) /= size(x)) return
        value = native_elliprf(x, y, z)
        status = 0
    end subroutine values_elliprf_array

    pure subroutine values_elliprd(x, y, z, value, status)
        !! Evaluate elliprd real scalar values.
        real(dp), intent(in) :: x !! first Carlson argument; native domain applies
        real(dp), intent(in) :: y !! second Carlson argument; native domain applies
        real(dp), intent(in) :: z !! third Carlson argument; native domain applies
        real(dp), intent(out) :: value !! elliptic integral value; native special values retained
        integer, intent(out) :: status !! 0 valid call; 1 mismatched lengths

        value = native_elliprd(x, y, z)
        status = 0
    end subroutine values_elliprd

    pure subroutine values_elliprd_array(x, y, z, value, status)
        !! Evaluate elliprd real paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays require shape (count); mismatch gives status 1 before evaluation.
        real(dp), intent(in) :: x(:) !! shape (count); first Carlson argument; native domain applies
        real(dp), intent(in) :: y(:) !! shape (count); second Carlson argument; native domain applies
        real(dp), intent(in) :: z(:) !! shape (count); third Carlson argument; native domain applies
        real(dp), intent(out) :: value(:) !! shape (count); elliptic integral value; native special values retained
        integer, intent(out) :: status !! 0 valid call; 1 mismatched lengths

        status = 1
        if (size(y) /= size(x)) return
        if (size(z) /= size(x)) return
        if (size(value) /= size(x)) return
        value = native_elliprd(x, y, z)
        status = 0
    end subroutine values_elliprd_array

    pure subroutine values_elliprg(x, y, z, value, status)
        !! Evaluate elliprg real scalar values.
        real(dp), intent(in) :: x !! first Carlson argument; native domain applies
        real(dp), intent(in) :: y !! second Carlson argument; native domain applies
        real(dp), intent(in) :: z !! third Carlson argument; native domain applies
        real(dp), intent(out) :: value !! elliptic integral value; native special values retained
        integer, intent(out) :: status !! 0 valid call; 1 mismatched lengths

        value = native_elliprg(x, y, z)
        status = 0
    end subroutine values_elliprg

    pure subroutine values_elliprg_array(x, y, z, value, status)
        !! Evaluate elliprg real paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays require shape (count); mismatch gives status 1 before evaluation.
        real(dp), intent(in) :: x(:) !! shape (count); first Carlson argument; native domain applies
        real(dp), intent(in) :: y(:) !! shape (count); second Carlson argument; native domain applies
        real(dp), intent(in) :: z(:) !! shape (count); third Carlson argument; native domain applies
        real(dp), intent(out) :: value(:) !! shape (count); elliptic integral value; native special values retained
        integer, intent(out) :: status !! 0 valid call; 1 mismatched lengths

        status = 1
        if (size(y) /= size(x)) return
        if (size(z) /= size(x)) return
        if (size(value) /= size(x)) return
        value = native_elliprg(x, y, z)
        status = 0
    end subroutine values_elliprg_array

    pure subroutine values_elliprj(x, y, z, p, value, status)
        !! Evaluate elliprj real scalar values.
        real(dp), intent(in) :: x !! first Carlson argument; native domain applies
        real(dp), intent(in) :: y !! second Carlson argument; native domain applies
        real(dp), intent(in) :: z !! third Carlson argument; native domain applies
        real(dp), intent(in) :: p !! Carlson RJ pole argument; native domain applies
        real(dp), intent(out) :: value !! elliptic integral value; native special values retained
        integer, intent(out) :: status !! 0 valid call; 1 mismatched lengths

        value = native_elliprj(x, y, z, p)
        status = 0
    end subroutine values_elliprj

    pure subroutine values_elliprj_array(x, y, z, p, value, status)
        !! Evaluate elliprj real paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays require shape (count); mismatch gives status 1 before evaluation.
        real(dp), intent(in) :: x(:) !! shape (count); first Carlson argument; native domain applies
        real(dp), intent(in) :: y(:) !! shape (count); second Carlson argument; native domain applies
        real(dp), intent(in) :: z(:) !! shape (count); third Carlson argument; native domain applies
        real(dp), intent(in) :: p(:) !! shape (count); Carlson RJ pole argument; native domain applies
        real(dp), intent(out) :: value(:) !! shape (count); elliptic integral value; native special values retained
        integer, intent(out) :: status !! 0 valid call; 1 mismatched lengths

        status = 1
        if (size(y) /= size(x)) return
        if (size(z) /= size(x)) return
        if (size(p) /= size(x)) return
        if (size(value) /= size(x)) return
        value = native_elliprj(x, y, z, p)
        status = 0
    end subroutine values_elliprj_array

end module scifort_carlson_elliptic_values_bridge
