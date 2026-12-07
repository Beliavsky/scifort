! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_bessel_integrals_bridge
    !! Checked transport for existing numerical routines.
    use scifort_kinds, only : dp
    use scifort_bessel_integrals, only : native_itj0y0 => itj0y0
    use scifort_bessel_integrals, only : native_it2j0y0 => it2j0y0
    use scifort_bessel_integrals, only : native_iti0k0 => iti0k0
    use scifort_bessel_integrals, only : native_it2i0k0 => it2i0k0
    implicit none
    private
    public :: values_itj0y0
    public :: values_itj0y0_array
    public :: values_it2j0y0
    public :: values_it2j0y0_array
    public :: values_iti0k0
    public :: values_iti0k0_array
    public :: values_it2i0k0
    public :: values_it2i0k0_array
contains

    pure subroutine values_itj0y0(x, ij0, iy0, status)
        !! Evaluate existing itj0y0 with native domains and endpoint behavior.
        real(dp), intent(in) :: x !! real integration argument; negative Y/K outputs are NaN
        real(dp), intent(out) :: ij0 !! native J0-related integral
        real(dp), intent(out) :: iy0 !! native Y0-related integral
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; 2 numerical failure; 3 allocation shape error

        status = 1
        call native_itj0y0(x, ij0, iy0)
        status = 0
    end subroutine values_itj0y0

    pure subroutine values_itj0y0_array(x, ij0, iy0, status)
        !! Evaluate existing itj0y0 with native domains and endpoint behavior.
        !! @dimension count = size(x)
        !! @require count >= 0
        real(dp), intent(in) :: x(:) !! shape (count); real integration argument; negative Y/K outputs are NaN
        real(dp), intent(out) :: ij0(:) !! shape (count); native J0-related integral
        real(dp), intent(out) :: iy0(:) !! shape (count); native Y0-related integral
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; 2 numerical failure; 3 allocation shape error
        integer :: i

        status = 1
        if (size(ij0) /= size(x)) return
        if (size(iy0) /= size(x)) return
        do i = 1, size(x)
            call native_itj0y0(x(i), ij0(i), iy0(i))
        end do
        status = 0
    end subroutine values_itj0y0_array

    pure subroutine values_it2j0y0(x, ij0, iy0, status)
        !! Evaluate existing it2j0y0 with native domains and endpoint behavior.
        real(dp), intent(in) :: x !! real integration argument; negative Y/K outputs are NaN
        real(dp), intent(out) :: ij0 !! native J0-related integral
        real(dp), intent(out) :: iy0 !! native Y0-related integral
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; 2 numerical failure; 3 allocation shape error

        status = 1
        call native_it2j0y0(x, ij0, iy0)
        status = 0
    end subroutine values_it2j0y0

    pure subroutine values_it2j0y0_array(x, ij0, iy0, status)
        !! Evaluate existing it2j0y0 with native domains and endpoint behavior.
        !! @dimension count = size(x)
        !! @require count >= 0
        real(dp), intent(in) :: x(:) !! shape (count); real integration argument; negative Y/K outputs are NaN
        real(dp), intent(out) :: ij0(:) !! shape (count); native J0-related integral
        real(dp), intent(out) :: iy0(:) !! shape (count); native Y0-related integral
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; 2 numerical failure; 3 allocation shape error
        integer :: i

        status = 1
        if (size(ij0) /= size(x)) return
        if (size(iy0) /= size(x)) return
        do i = 1, size(x)
            call native_it2j0y0(x(i), ij0(i), iy0(i))
        end do
        status = 0
    end subroutine values_it2j0y0_array

    pure subroutine values_iti0k0(x, ii0, ik0, status)
        !! Evaluate existing iti0k0 with native domains and endpoint behavior.
        real(dp), intent(in) :: x !! real integration argument; negative Y/K outputs are NaN
        real(dp), intent(out) :: ii0 !! native I0-related integral
        real(dp), intent(out) :: ik0 !! native K0-related integral
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; 2 numerical failure; 3 allocation shape error

        status = 1
        call native_iti0k0(x, ii0, ik0)
        status = 0
    end subroutine values_iti0k0

    pure subroutine values_iti0k0_array(x, ii0, ik0, status)
        !! Evaluate existing iti0k0 with native domains and endpoint behavior.
        !! @dimension count = size(x)
        !! @require count >= 0
        real(dp), intent(in) :: x(:) !! shape (count); real integration argument; negative Y/K outputs are NaN
        real(dp), intent(out) :: ii0(:) !! shape (count); native I0-related integral
        real(dp), intent(out) :: ik0(:) !! shape (count); native K0-related integral
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; 2 numerical failure; 3 allocation shape error
        integer :: i

        status = 1
        if (size(ii0) /= size(x)) return
        if (size(ik0) /= size(x)) return
        do i = 1, size(x)
            call native_iti0k0(x(i), ii0(i), ik0(i))
        end do
        status = 0
    end subroutine values_iti0k0_array

    pure subroutine values_it2i0k0(x, ii0, ik0, status)
        !! Evaluate existing it2i0k0 with native domains and endpoint behavior.
        real(dp), intent(in) :: x !! real integration argument; negative Y/K outputs are NaN
        real(dp), intent(out) :: ii0 !! native I0-related integral
        real(dp), intent(out) :: ik0 !! native K0-related integral
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; 2 numerical failure; 3 allocation shape error

        status = 1
        call native_it2i0k0(x, ii0, ik0)
        status = 0
    end subroutine values_it2i0k0

    pure subroutine values_it2i0k0_array(x, ii0, ik0, status)
        !! Evaluate existing it2i0k0 with native domains and endpoint behavior.
        !! @dimension count = size(x)
        !! @require count >= 0
        real(dp), intent(in) :: x(:) !! shape (count); real integration argument; negative Y/K outputs are NaN
        real(dp), intent(out) :: ii0(:) !! shape (count); native I0-related integral
        real(dp), intent(out) :: ik0(:) !! shape (count); native K0-related integral
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; 2 numerical failure; 3 allocation shape error
        integer :: i

        status = 1
        if (size(ii0) /= size(x)) return
        if (size(ik0) /= size(x)) return
        do i = 1, size(x)
            call native_it2i0k0(x(i), ii0(i), ik0(i))
        end do
        status = 0
    end subroutine values_it2i0k0_array

end module scifort_bessel_integrals_bridge
