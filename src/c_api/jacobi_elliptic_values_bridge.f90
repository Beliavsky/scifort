! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_jacobi_elliptic_values_bridge
    !! Checked scalar and paired-array transport for existing elliptic functions.
    use scifort_kinds, only : dp
    use scifort_jacobi_elliptic, only : &
        native_ellipj => ellipj
    implicit none
    private
    public :: values_ellipj
    public :: values_ellipj_array
contains

    pure subroutine values_ellipj(u, m, sn, cn, dn, ph, status)
        !! Evaluate ellipj real scalar values.
        real(dp), intent(in) :: u !! real Jacobi argument
        real(dp), intent(in) :: m !! Legendre parameter in [0,1]
        real(dp), intent(out) :: sn !! Jacobi sn(u|m)
        real(dp), intent(out) :: cn !! Jacobi cn(u|m)
        real(dp), intent(out) :: dn !! Jacobi dn(u|m)
        real(dp), intent(out) :: ph !! unwrapped Jacobi amplitude in radians
        integer, intent(out) :: status !! 0 valid call; 1 mismatched lengths

        call native_ellipj(u, m, sn, cn, dn, ph)
        status = 0
    end subroutine values_ellipj

    pure subroutine values_ellipj_array(u, m, sn, cn, dn, ph, status)
        !! Evaluate ellipj real paired arrays.
        !! @dimension count = size(u)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays require shape (count); mismatch gives status 1 before evaluation.
        real(dp), intent(in) :: u(:) !! shape (count); real Jacobi argument
        real(dp), intent(in) :: m(:) !! shape (count); Legendre parameter in [0,1]
        real(dp), intent(out) :: sn(:) !! shape (count); Jacobi sn(u|m)
        real(dp), intent(out) :: cn(:) !! shape (count); Jacobi cn(u|m)
        real(dp), intent(out) :: dn(:) !! shape (count); Jacobi dn(u|m)
        real(dp), intent(out) :: ph(:) !! shape (count); unwrapped Jacobi amplitude in radians
        integer, intent(out) :: status !! 0 valid call; 1 mismatched lengths

        status = 1
        if (size(m) /= size(u)) return
        if (size(sn) /= size(u)) return
        if (size(cn) /= size(u)) return
        if (size(dn) /= size(u)) return
        if (size(ph) /= size(u)) return
        call native_ellipj(u, m, sn, cn, dn, ph)
        status = 0
    end subroutine values_ellipj_array

end module scifort_jacobi_elliptic_values_bridge
