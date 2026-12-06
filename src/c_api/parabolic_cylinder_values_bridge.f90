! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_parabolic_cylinder_values_bridge
    !! Checked transport for existing special-function values and sequences.
    use scifort_kinds, only : dp
    use scifort_parabolic_cylinder, only : &
        native_pbdv => pbdv, &
        native_pbvv => pbvv, &
        native_pbwa => pbwa, &
        native_pbdv_seq => pbdv_seq, &
        native_pbvv_seq => pbvv_seq, &
        native_pbdn_seq => pbdn_seq
    implicit none
    private
    public :: values_pbdv
    public :: values_pbdv_array
    public :: values_pbvv
    public :: values_pbvv_array
    public :: values_pbwa
    public :: values_pbwa_array
    public :: values_pbdv_seq
    public :: values_pbvv_seq
    public :: values_pbdn_seq
contains

    pure subroutine values_pbdv(v, x, d, dprime, status)
        !! Evaluate existing pbdv without numerical changes.
        real(dp), intent(in) :: v !! real order
        real(dp), intent(in) :: x !! real evaluation argument
        real(dp), intent(out) :: d !! D_v(x)
        real(dp), intent(out) :: dprime !! derivative of D_v(x) with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/order; native NaNs retained

        status = 1
        call native_pbdv(v, x, d, dprime)
        status = 0
    end subroutine values_pbdv

    pure subroutine values_pbdv_array(v, x, d, dprime, status)
        !! Evaluate existing pbdv on paired arrays.
        !! @dimension count = size(v)
        !! @require count >= 0
        real(dp), intent(in) :: v(:) !! shape (count); real order
        real(dp), intent(in) :: x(:) !! shape (count); real evaluation argument
        real(dp), intent(out) :: d(:) !! shape (count); D_v(x)
        real(dp), intent(out) :: dprime(:) !! shape (count); derivative of D_v(x) with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/order; native NaNs retained
        integer :: i

        status = 1
        if (size(x) /= size(v)) return
        if (size(d) /= size(v)) return
        if (size(dprime) /= size(v)) return
        do i = 1, size(v)
            call native_pbdv(v(i), x(i), d(i), dprime(i))
        end do
        status = 0
    end subroutine values_pbdv_array

    pure subroutine values_pbvv(v, x, vv, vprime, status)
        !! Evaluate existing pbvv without numerical changes.
        real(dp), intent(in) :: v !! real order
        real(dp), intent(in) :: x !! real evaluation argument
        real(dp), intent(out) :: vv !! V_v(x)
        real(dp), intent(out) :: vprime !! derivative of V_v(x) with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/order; native NaNs retained

        status = 1
        call native_pbvv(v, x, vv, vprime)
        status = 0
    end subroutine values_pbvv

    pure subroutine values_pbvv_array(v, x, vv, vprime, status)
        !! Evaluate existing pbvv on paired arrays.
        !! @dimension count = size(v)
        !! @require count >= 0
        real(dp), intent(in) :: v(:) !! shape (count); real order
        real(dp), intent(in) :: x(:) !! shape (count); real evaluation argument
        real(dp), intent(out) :: vv(:) !! shape (count); V_v(x)
        real(dp), intent(out) :: vprime(:) !! shape (count); derivative of V_v(x) with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/order; native NaNs retained
        integer :: i

        status = 1
        if (size(x) /= size(v)) return
        if (size(vv) /= size(v)) return
        if (size(vprime) /= size(v)) return
        do i = 1, size(v)
            call native_pbvv(v(i), x(i), vv(i), vprime(i))
        end do
        status = 0
    end subroutine values_pbvv_array

    pure subroutine values_pbwa(a, x, w, wprime, status)
        !! Evaluate existing pbwa without numerical changes.
        real(dp), intent(in) :: a !! real W parameter; native compatibility domain abs(a) <= 5
        real(dp), intent(in) :: x !! real evaluation argument
        real(dp), intent(out) :: w !! W(a,x)
        real(dp), intent(out) :: wprime !! derivative of W(a,x) with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/order; native NaNs retained

        status = 1
        call native_pbwa(a, x, w, wprime)
        status = 0
    end subroutine values_pbwa

    pure subroutine values_pbwa_array(a, x, w, wprime, status)
        !! Evaluate existing pbwa on paired arrays.
        !! @dimension count = size(a)
        !! @require count >= 0
        real(dp), intent(in) :: a(:) !! shape (count); real W parameter; native compatibility domain abs(a) <= 5
        real(dp), intent(in) :: x(:) !! shape (count); real evaluation argument
        real(dp), intent(out) :: w(:) !! shape (count); W(a,x)
        real(dp), intent(out) :: wprime(:) !! shape (count); derivative of W(a,x) with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/order; native NaNs retained
        integer :: i

        status = 1
        if (size(x) /= size(a)) return
        if (size(w) /= size(a)) return
        if (size(wprime) /= size(a)) return
        do i = 1, size(a)
            call native_pbwa(a(i), x(i), w(i), wprime(i))
        end do
        status = 0
    end subroutine values_pbwa_array

    pure subroutine values_pbdv_seq(v, x, dv, dpdx, status)
        !! Evaluate existing pbdv_seq without numerical changes.
        !! Successful result count = max(int(v),1)+1.
        !! @dimension count = size(dv)
        !! @require count >= 2
        real(dp), intent(in) :: v !! real order
        real(dp), intent(in) :: x !! real evaluation argument
        real(dp), allocatable, intent(out) :: dv(:) !! shape (count); D values in increasing sequence order
        real(dp), allocatable, intent(out) :: dpdx(:) !! shape (count); D derivatives with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/order; native NaNs retained

        status = 1
        call native_pbdv_seq(v, x, dv, dpdx, status)
    end subroutine values_pbdv_seq

    pure subroutine values_pbvv_seq(v, x, vv, vp, status)
        !! Evaluate existing pbvv_seq without numerical changes.
        !! Successful result count = max(int(v),1)+1.
        !! @dimension count = size(vv)
        !! @require count >= 2
        real(dp), intent(in) :: v !! real order
        real(dp), intent(in) :: x !! real evaluation argument
        real(dp), allocatable, intent(out) :: vv(:) !! shape (count); V values
        real(dp), allocatable, intent(out) :: vp(:) !! shape (count); V derivatives with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/order; native NaNs retained

        status = 1
        call native_pbvv_seq(v, x, vv, vp, status)
    end subroutine values_pbvv_seq

    pure subroutine values_pbdn_seq(n, z, dn, dpdz, status)
        !! Evaluate existing pbdn_seq without numerical changes.
        !! Successful result count = max(n,1)+1.
        !! @dimension count = size(dn)
        !! @require count >= 2
        !! @dimension one = size(z)
        !! @require one >= 1
        integer, intent(in) :: n !! highest integer order, 0..100000; zero also returns order one
        complex(dp), intent(in) :: z(:) !! shape (one); complex evaluation argument; one = 1
        complex(dp), allocatable, intent(out) :: dn(:) !! shape (count); D_k(z), starting at k=0
        complex(dp), allocatable, intent(out) :: dpdz(:) !! shape (count); D derivatives with respect to z
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/order; native NaNs retained

        status = 1
        if (size(z) /= 1) return
        call native_pbdn_seq(n, z(1), dn, dpdz, status)
    end subroutine values_pbdn_seq

end module scifort_parabolic_cylinder_values_bridge
