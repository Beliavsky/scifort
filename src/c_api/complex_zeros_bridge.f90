! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_complex_zeros_bridge
    !! Checked transport for existing numerical routines.
    use scifort_kinds, only : dp
    use scifort_erf_zeros, only : native_erf_zeros => erf_zeros
    use scifort_fresnel_zeros, only : native_fresnel_zeros => fresnel_zeros
    use scifort_fresnel_zeros, only : native_fresnels_zeros => fresnels_zeros
    use scifort_fresnel_zeros, only : native_fresnelc_zeros => fresnelc_zeros
    implicit none
    private
    public :: values_erf_zeros
    public :: values_fresnel_zeros
    public :: values_fresnels_zeros
    public :: values_fresnelc_zeros
contains

    pure subroutine values_erf_zeros(nt, zeros, status)
        !! Successful result length count = nt; native allocations remain in Fortran.
        !! @dimension count = size(zeros)
        !! @require count >= 1
        integer, intent(in) :: nt !! number of first-quadrant nonzero roots, 1..32766
        complex(dp), allocatable, intent(out) :: zeros(:) !! shape (count); first-quadrant roots by increasing magnitude
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; 2 numerical failure; 3 allocation shape error

        status = 1
        if (nt < 1 .or. nt > 32766) return
        call native_erf_zeros(nt, zeros, status)
    end subroutine values_erf_zeros

    pure subroutine values_fresnel_zeros(nt, zeros_sine, zeros_cosine, status)
        !! Successful result length count = nt; native allocations remain in Fortran.
        !! @dimension count = size(zeros_sine)
        !! @require count >= 1
        integer, intent(in) :: nt !! number of first-quadrant nonzero roots, 1..32766
        complex(dp), allocatable, intent(out) :: zeros_sine(:) !! shape (count); first-quadrant Fresnel S roots
        complex(dp), allocatable, intent(out) :: zeros_cosine(:) !! shape (count); first-quadrant Fresnel C roots
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; 2 numerical failure; 3 allocation shape error

        status = 1
        if (nt < 1 .or. nt > 32766) return
        call native_fresnel_zeros(nt, zeros_sine, zeros_cosine, status)
    end subroutine values_fresnel_zeros

    pure subroutine values_fresnels_zeros(nt, zeros, status)
        !! Successful result length count = nt; native allocations remain in Fortran.
        !! @dimension count = size(zeros)
        !! @require count >= 1
        integer, intent(in) :: nt !! number of first-quadrant nonzero roots, 1..32766
        complex(dp), allocatable, intent(out) :: zeros(:) !! shape (count); first-quadrant roots by increasing magnitude
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; 2 numerical failure; 3 allocation shape error

        status = 1
        if (nt < 1 .or. nt > 32766) return
        call native_fresnels_zeros(nt, zeros, status)
    end subroutine values_fresnels_zeros

    pure subroutine values_fresnelc_zeros(nt, zeros, status)
        !! Successful result length count = nt; native allocations remain in Fortran.
        !! @dimension count = size(zeros)
        !! @require count >= 1
        integer, intent(in) :: nt !! number of first-quadrant nonzero roots, 1..32766
        complex(dp), allocatable, intent(out) :: zeros(:) !! shape (count); first-quadrant roots by increasing magnitude
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; 2 numerical failure; 3 allocation shape error

        status = 1
        if (nt < 1 .or. nt > 32766) return
        call native_fresnelc_zeros(nt, zeros, status)
    end subroutine values_fresnelc_zeros

end module scifort_complex_zeros_bridge
