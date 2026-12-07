! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_kelvin_values_bridge
    !! Checked values, roots and coefficient transport without new numerical algorithms.
    use scifort_kinds, only : dp
    use scifort_kelvin, only : &
        native_ber => ber, &
        native_bei => bei, &
        native_ker => ker, &
        native_kei => kei, &
        native_berp => berp, &
        native_beip => beip, &
        native_kerp => kerp, &
        native_keip => keip, &
        native_kelvin => kelvin, &
        native_ber_zeros => ber_zeros, &
        native_bei_zeros => bei_zeros, &
        native_ker_zeros => ker_zeros, &
        native_kei_zeros => kei_zeros, &
        native_berp_zeros => berp_zeros, &
        native_beip_zeros => beip_zeros, &
        native_kerp_zeros => kerp_zeros, &
        native_keip_zeros => keip_zeros, &
        native_kelvin_zeros => kelvin_zeros
    implicit none
    private
    public :: values_ber
    public :: values_ber_array
    public :: values_bei
    public :: values_bei_array
    public :: values_ker
    public :: values_ker_array
    public :: values_kei
    public :: values_kei_array
    public :: values_berp
    public :: values_berp_array
    public :: values_beip
    public :: values_beip_array
    public :: values_kerp
    public :: values_kerp_array
    public :: values_keip
    public :: values_keip_array
    public :: values_kelvin
    public :: values_kelvin_array
    public :: values_ber_zeros
    public :: values_bei_zeros
    public :: values_ker_zeros
    public :: values_kei_zeros
    public :: values_berp_zeros
    public :: values_beip_zeros
    public :: values_kerp_zeros
    public :: values_keip_zeros
    public :: values_kelvin_zeros
contains

    pure subroutine values_ber(x, value, status)
        !! Evaluate existing ber with checked output storage.
        real(dp), intent(in) :: x !! real Kelvin argument; K family requires x >= 0
        real(dp), intent(out) :: value !! native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        value = native_ber(x)
        status = 0
    end subroutine values_ber

    pure subroutine values_ber_array(x, value, status)
        !! Evaluate existing ber on paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        real(dp), intent(in) :: x(:) !! shape (count); real Kelvin argument; K family requires x >= 0
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained
        integer :: i

        status = 1
        if (size(value) /= size(x)) return
        do i = 1, size(x)
            value(i) = native_ber(x(i))
        end do
        status = 0
    end subroutine values_ber_array

    pure subroutine values_bei(x, value, status)
        !! Evaluate existing bei with checked output storage.
        real(dp), intent(in) :: x !! real Kelvin argument; K family requires x >= 0
        real(dp), intent(out) :: value !! native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        value = native_bei(x)
        status = 0
    end subroutine values_bei

    pure subroutine values_bei_array(x, value, status)
        !! Evaluate existing bei on paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        real(dp), intent(in) :: x(:) !! shape (count); real Kelvin argument; K family requires x >= 0
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained
        integer :: i

        status = 1
        if (size(value) /= size(x)) return
        do i = 1, size(x)
            value(i) = native_bei(x(i))
        end do
        status = 0
    end subroutine values_bei_array

    pure subroutine values_ker(x, value, status)
        !! Evaluate existing ker with checked output storage.
        real(dp), intent(in) :: x !! real Kelvin argument; K family requires x >= 0
        real(dp), intent(out) :: value !! native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        value = native_ker(x)
        status = 0
    end subroutine values_ker

    pure subroutine values_ker_array(x, value, status)
        !! Evaluate existing ker on paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        real(dp), intent(in) :: x(:) !! shape (count); real Kelvin argument; K family requires x >= 0
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained
        integer :: i

        status = 1
        if (size(value) /= size(x)) return
        do i = 1, size(x)
            value(i) = native_ker(x(i))
        end do
        status = 0
    end subroutine values_ker_array

    pure subroutine values_kei(x, value, status)
        !! Evaluate existing kei with checked output storage.
        real(dp), intent(in) :: x !! real Kelvin argument; K family requires x >= 0
        real(dp), intent(out) :: value !! native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        value = native_kei(x)
        status = 0
    end subroutine values_kei

    pure subroutine values_kei_array(x, value, status)
        !! Evaluate existing kei on paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        real(dp), intent(in) :: x(:) !! shape (count); real Kelvin argument; K family requires x >= 0
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained
        integer :: i

        status = 1
        if (size(value) /= size(x)) return
        do i = 1, size(x)
            value(i) = native_kei(x(i))
        end do
        status = 0
    end subroutine values_kei_array

    pure subroutine values_berp(x, value, status)
        !! Evaluate existing berp with checked output storage.
        real(dp), intent(in) :: x !! real Kelvin argument; K family requires x >= 0
        real(dp), intent(out) :: value !! native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        value = native_berp(x)
        status = 0
    end subroutine values_berp

    pure subroutine values_berp_array(x, value, status)
        !! Evaluate existing berp on paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        real(dp), intent(in) :: x(:) !! shape (count); real Kelvin argument; K family requires x >= 0
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained
        integer :: i

        status = 1
        if (size(value) /= size(x)) return
        do i = 1, size(x)
            value(i) = native_berp(x(i))
        end do
        status = 0
    end subroutine values_berp_array

    pure subroutine values_beip(x, value, status)
        !! Evaluate existing beip with checked output storage.
        real(dp), intent(in) :: x !! real Kelvin argument; K family requires x >= 0
        real(dp), intent(out) :: value !! native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        value = native_beip(x)
        status = 0
    end subroutine values_beip

    pure subroutine values_beip_array(x, value, status)
        !! Evaluate existing beip on paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        real(dp), intent(in) :: x(:) !! shape (count); real Kelvin argument; K family requires x >= 0
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained
        integer :: i

        status = 1
        if (size(value) /= size(x)) return
        do i = 1, size(x)
            value(i) = native_beip(x(i))
        end do
        status = 0
    end subroutine values_beip_array

    pure subroutine values_kerp(x, value, status)
        !! Evaluate existing kerp with checked output storage.
        real(dp), intent(in) :: x !! real Kelvin argument; K family requires x >= 0
        real(dp), intent(out) :: value !! native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        value = native_kerp(x)
        status = 0
    end subroutine values_kerp

    pure subroutine values_kerp_array(x, value, status)
        !! Evaluate existing kerp on paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        real(dp), intent(in) :: x(:) !! shape (count); real Kelvin argument; K family requires x >= 0
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained
        integer :: i

        status = 1
        if (size(value) /= size(x)) return
        do i = 1, size(x)
            value(i) = native_kerp(x(i))
        end do
        status = 0
    end subroutine values_kerp_array

    pure subroutine values_keip(x, value, status)
        !! Evaluate existing keip with checked output storage.
        real(dp), intent(in) :: x !! real Kelvin argument; K family requires x >= 0
        real(dp), intent(out) :: value !! native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        value = native_keip(x)
        status = 0
    end subroutine values_keip

    pure subroutine values_keip_array(x, value, status)
        !! Evaluate existing keip on paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        real(dp), intent(in) :: x(:) !! shape (count); real Kelvin argument; K family requires x >= 0
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained
        integer :: i

        status = 1
        if (size(value) /= size(x)) return
        do i = 1, size(x)
            value(i) = native_keip(x(i))
        end do
        status = 0
    end subroutine values_keip_array

    pure subroutine values_kelvin(x, be, ke, bep, kep, status)
        !! Evaluate existing kelvin with checked output storage.
        !! @dimension one = size(be)
        !! @require one >= 1
        real(dp), intent(in) :: x !! real Kelvin argument; K family requires x >= 0
        complex(dp), intent(out) :: be(:) !! shape (one); ber + i*bei
        complex(dp), intent(out) :: ke(:) !! shape (one); ker + i*kei
        complex(dp), intent(out) :: bep(:) !! shape (one); ber derivative + i*bei derivative
        complex(dp), intent(out) :: kep(:) !! shape (one); ker derivative + i*kei derivative
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        if (size(be) /= 1) return
        if (size(ke) /= 1) return
        if (size(bep) /= 1) return
        if (size(kep) /= 1) return
        call native_kelvin(x, be(1), ke(1), bep(1), kep(1))
        status = 0
    end subroutine values_kelvin

    pure subroutine values_kelvin_array(x, be, ke, bep, kep, status)
        !! Evaluate existing kelvin on paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        real(dp), intent(in) :: x(:) !! shape (count); real Kelvin argument; K family requires x >= 0
        complex(dp), intent(out) :: be(:) !! shape (count); ber + i*bei
        complex(dp), intent(out) :: ke(:) !! shape (count); ker + i*kei
        complex(dp), intent(out) :: bep(:) !! shape (count); ber derivative + i*bei derivative
        complex(dp), intent(out) :: kep(:) !! shape (count); ker derivative + i*kei derivative
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained
        integer :: i

        status = 1
        if (size(be) /= size(x)) return
        if (size(ke) /= size(x)) return
        if (size(bep) /= size(x)) return
        if (size(kep) /= size(x)) return
        do i = 1, size(x)
            call native_kelvin(x(i), be(i), ke(i), bep(i), kep(i))
        end do
        status = 0
    end subroutine values_kelvin_array

    pure subroutine values_ber_zeros(nt, zeros, status)
        !! Evaluate existing ber_zeros with checked output storage.
        !! Required extent count = nt; only strictly positive roots are returned.
        !! @dimension count = size(zeros)
        !! @require count >= 1
        integer, intent(in) :: nt !! positive roots requested per family, 1..200
        real(dp), allocatable, intent(out) :: zeros(:) !! shape (count); strictly positive roots in increasing order
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        call native_ber_zeros( &
            nt, zeros, status)
    end subroutine values_ber_zeros

    pure subroutine values_bei_zeros(nt, zeros, status)
        !! Evaluate existing bei_zeros with checked output storage.
        !! Required extent count = nt; only strictly positive roots are returned.
        !! @dimension count = size(zeros)
        !! @require count >= 1
        integer, intent(in) :: nt !! positive roots requested per family, 1..200
        real(dp), allocatable, intent(out) :: zeros(:) !! shape (count); strictly positive roots in increasing order
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        call native_bei_zeros( &
            nt, zeros, status)
    end subroutine values_bei_zeros

    pure subroutine values_ker_zeros(nt, zeros, status)
        !! Evaluate existing ker_zeros with checked output storage.
        !! Required extent count = nt; only strictly positive roots are returned.
        !! @dimension count = size(zeros)
        !! @require count >= 1
        integer, intent(in) :: nt !! positive roots requested per family, 1..200
        real(dp), allocatable, intent(out) :: zeros(:) !! shape (count); strictly positive roots in increasing order
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        call native_ker_zeros( &
            nt, zeros, status)
    end subroutine values_ker_zeros

    pure subroutine values_kei_zeros(nt, zeros, status)
        !! Evaluate existing kei_zeros with checked output storage.
        !! Required extent count = nt; only strictly positive roots are returned.
        !! @dimension count = size(zeros)
        !! @require count >= 1
        integer, intent(in) :: nt !! positive roots requested per family, 1..200
        real(dp), allocatable, intent(out) :: zeros(:) !! shape (count); strictly positive roots in increasing order
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        call native_kei_zeros( &
            nt, zeros, status)
    end subroutine values_kei_zeros

    pure subroutine values_berp_zeros(nt, zeros, status)
        !! Evaluate existing berp_zeros with checked output storage.
        !! Required extent count = nt; only strictly positive roots are returned.
        !! @dimension count = size(zeros)
        !! @require count >= 1
        integer, intent(in) :: nt !! positive roots requested per family, 1..200
        real(dp), allocatable, intent(out) :: zeros(:) !! shape (count); strictly positive roots in increasing order
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        call native_berp_zeros( &
            nt, zeros, status)
    end subroutine values_berp_zeros

    pure subroutine values_beip_zeros(nt, zeros, status)
        !! Evaluate existing beip_zeros with checked output storage.
        !! Required extent count = nt; only strictly positive roots are returned.
        !! @dimension count = size(zeros)
        !! @require count >= 1
        integer, intent(in) :: nt !! positive roots requested per family, 1..200
        real(dp), allocatable, intent(out) :: zeros(:) !! shape (count); strictly positive roots in increasing order
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        call native_beip_zeros( &
            nt, zeros, status)
    end subroutine values_beip_zeros

    pure subroutine values_kerp_zeros(nt, zeros, status)
        !! Evaluate existing kerp_zeros with checked output storage.
        !! Required extent count = nt; only strictly positive roots are returned.
        !! @dimension count = size(zeros)
        !! @require count >= 1
        integer, intent(in) :: nt !! positive roots requested per family, 1..200
        real(dp), allocatable, intent(out) :: zeros(:) !! shape (count); strictly positive roots in increasing order
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        call native_kerp_zeros( &
            nt, zeros, status)
    end subroutine values_kerp_zeros

    pure subroutine values_keip_zeros(nt, zeros, status)
        !! Evaluate existing keip_zeros with checked output storage.
        !! Required extent count = nt; only strictly positive roots are returned.
        !! @dimension count = size(zeros)
        !! @require count >= 1
        integer, intent(in) :: nt !! positive roots requested per family, 1..200
        real(dp), allocatable, intent(out) :: zeros(:) !! shape (count); strictly positive roots in increasing order
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        call native_keip_zeros( &
            nt, zeros, status)
    end subroutine values_keip_zeros

    pure subroutine values_kelvin_zeros(nt, berz, beiz, kerz, keiz, berpz, beipz, kerpz, keipz, status)
        !! Evaluate existing kelvin_zeros with checked output storage.
        !! Required extent count = nt; only strictly positive roots are returned.
        !! @dimension count = size(berz)
        !! @require count >= 1
        integer, intent(in) :: nt !! positive roots requested per family, 1..200
        real(dp), allocatable, intent(out) :: berz(:) !! shape (count); strictly positive roots in increasing order
        real(dp), allocatable, intent(out) :: beiz(:) !! shape (count); strictly positive roots in increasing order
        real(dp), allocatable, intent(out) :: kerz(:) !! shape (count); strictly positive roots in increasing order
        real(dp), allocatable, intent(out) :: keiz(:) !! shape (count); strictly positive roots in increasing order
        real(dp), allocatable, intent(out) :: berpz(:) !! shape (count); strictly positive roots in increasing order
        real(dp), allocatable, intent(out) :: beipz(:) !! shape (count); strictly positive roots in increasing order
        real(dp), allocatable, intent(out) :: kerpz(:) !! shape (count); strictly positive roots in increasing order
        real(dp), allocatable, intent(out) :: keipz(:) !! shape (count); strictly positive roots in increasing order
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; native errors retained

        status = 1
        call native_kelvin_zeros( &
            nt, berz, beiz, kerz, keiz, berpz, beipz, kerpz, keipz, status)
    end subroutine values_kelvin_zeros

end module scifort_kelvin_values_bridge
