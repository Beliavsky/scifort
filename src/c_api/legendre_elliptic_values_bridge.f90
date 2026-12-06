! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_legendre_elliptic_values_bridge
    !! Checked scalar and paired-array transport for existing elliptic functions.
    use scifort_kinds, only : dp
    use scifort_legendre_elliptic, only : &
        native_ellipk => ellipk, &
        native_ellipkm1 => ellipkm1, &
        native_ellipe => ellipe, &
        native_ellipkinc => ellipkinc, &
        native_ellipeinc => ellipeinc
    implicit none
    private
    public :: values_ellipk
    public :: values_ellipk_array
    public :: values_ellipkm1
    public :: values_ellipkm1_array
    public :: values_ellipe
    public :: values_ellipe_array
    public :: values_ellipkinc
    public :: values_ellipkinc_array
    public :: values_ellipeinc
    public :: values_ellipeinc_array
contains

    pure subroutine values_ellipk(m, value, status)
        !! Evaluate ellipk real scalar values.
        real(dp), intent(in) :: m !! Legendre parameter m, not modulus k
        real(dp), intent(out) :: value !! elliptic integral value; native special values retained
        integer, intent(out) :: status !! 0 valid call; 1 mismatched lengths

        value = native_ellipk(m)
        status = 0
    end subroutine values_ellipk

    pure subroutine values_ellipk_array(m, value, status)
        !! Evaluate ellipk real paired arrays.
        !! @dimension count = size(m)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays require shape (count); mismatch gives status 1 before evaluation.
        real(dp), intent(in) :: m(:) !! shape (count); Legendre parameter m, not modulus k
        real(dp), intent(out) :: value(:) !! shape (count); elliptic integral value; native special values retained
        integer, intent(out) :: status !! 0 valid call; 1 mismatched lengths

        status = 1
        if (size(value) /= size(m)) return
        value = native_ellipk(m)
        status = 0
    end subroutine values_ellipk_array

    pure subroutine values_ellipkm1(p, value, status)
        !! Evaluate ellipkm1 real scalar values.
        real(dp), intent(in) :: p !! complementary parameter 1-m
        real(dp), intent(out) :: value !! elliptic integral value; native special values retained
        integer, intent(out) :: status !! 0 valid call; 1 mismatched lengths

        value = native_ellipkm1(p)
        status = 0
    end subroutine values_ellipkm1

    pure subroutine values_ellipkm1_array(p, value, status)
        !! Evaluate ellipkm1 real paired arrays.
        !! @dimension count = size(p)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays require shape (count); mismatch gives status 1 before evaluation.
        real(dp), intent(in) :: p(:) !! shape (count); complementary parameter 1-m
        real(dp), intent(out) :: value(:) !! shape (count); elliptic integral value; native special values retained
        integer, intent(out) :: status !! 0 valid call; 1 mismatched lengths

        status = 1
        if (size(value) /= size(p)) return
        value = native_ellipkm1(p)
        status = 0
    end subroutine values_ellipkm1_array

    pure subroutine values_ellipe(m, value, status)
        !! Evaluate ellipe real scalar values.
        real(dp), intent(in) :: m !! Legendre parameter m, not modulus k
        real(dp), intent(out) :: value !! elliptic integral value; native special values retained
        integer, intent(out) :: status !! 0 valid call; 1 mismatched lengths

        value = native_ellipe(m)
        status = 0
    end subroutine values_ellipe

    pure subroutine values_ellipe_array(m, value, status)
        !! Evaluate ellipe real paired arrays.
        !! @dimension count = size(m)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays require shape (count); mismatch gives status 1 before evaluation.
        real(dp), intent(in) :: m(:) !! shape (count); Legendre parameter m, not modulus k
        real(dp), intent(out) :: value(:) !! shape (count); elliptic integral value; native special values retained
        integer, intent(out) :: status !! 0 valid call; 1 mismatched lengths

        status = 1
        if (size(value) /= size(m)) return
        value = native_ellipe(m)
        status = 0
    end subroutine values_ellipe_array

    pure subroutine values_ellipkinc(phi, m, value, status)
        !! Evaluate ellipkinc real scalar values.
        real(dp), intent(in) :: phi !! amplitude in radians
        real(dp), intent(in) :: m !! Legendre parameter m, not modulus k
        real(dp), intent(out) :: value !! elliptic integral value; native special values retained
        integer, intent(out) :: status !! 0 valid call; 1 mismatched lengths

        value = native_ellipkinc(phi, m)
        status = 0
    end subroutine values_ellipkinc

    pure subroutine values_ellipkinc_array(phi, m, value, status)
        !! Evaluate ellipkinc real paired arrays.
        !! @dimension count = size(phi)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays require shape (count); mismatch gives status 1 before evaluation.
        real(dp), intent(in) :: phi(:) !! shape (count); amplitude in radians
        real(dp), intent(in) :: m(:) !! shape (count); Legendre parameter m, not modulus k
        real(dp), intent(out) :: value(:) !! shape (count); elliptic integral value; native special values retained
        integer, intent(out) :: status !! 0 valid call; 1 mismatched lengths

        status = 1
        if (size(m) /= size(phi)) return
        if (size(value) /= size(phi)) return
        value = native_ellipkinc(phi, m)
        status = 0
    end subroutine values_ellipkinc_array

    pure subroutine values_ellipeinc(phi, m, value, status)
        !! Evaluate ellipeinc real scalar values.
        real(dp), intent(in) :: phi !! amplitude in radians
        real(dp), intent(in) :: m !! Legendre parameter m, not modulus k
        real(dp), intent(out) :: value !! elliptic integral value; native special values retained
        integer, intent(out) :: status !! 0 valid call; 1 mismatched lengths

        value = native_ellipeinc(phi, m)
        status = 0
    end subroutine values_ellipeinc

    pure subroutine values_ellipeinc_array(phi, m, value, status)
        !! Evaluate ellipeinc real paired arrays.
        !! @dimension count = size(phi)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays require shape (count); mismatch gives status 1 before evaluation.
        real(dp), intent(in) :: phi(:) !! shape (count); amplitude in radians
        real(dp), intent(in) :: m(:) !! shape (count); Legendre parameter m, not modulus k
        real(dp), intent(out) :: value(:) !! shape (count); elliptic integral value; native special values retained
        integer, intent(out) :: status !! 0 valid call; 1 mismatched lengths

        status = 1
        if (size(m) /= size(phi)) return
        if (size(value) /= size(phi)) return
        value = native_ellipeinc(phi, m)
        status = 0
    end subroutine values_ellipeinc_array

end module scifort_legendre_elliptic_values_bridge
