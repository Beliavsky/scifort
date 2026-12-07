! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_polynomial_coefficients_bridge
    !! Checked transport for existing orthogonal-polynomial numerical routines.
    use scifort_kinds, only : dp
    use scifort_orthogonal_constructors, only : native_legendre => legendre
    use scifort_orthogonal_constructors, only : native_jacobi => jacobi
    use scifort_orthogonal_constructors, only : native_gegenbauer => gegenbauer
    use scifort_orthogonal_constructors, only : native_laguerre => laguerre
    use scifort_orthogonal_constructors, only : native_genlaguerre => genlaguerre
    use scifort_orthogonal_constructors, only : native_hermite => hermite
    use scifort_orthogonal_constructors, only : native_hermitenorm => hermitenorm
    use scifort_orthogonal_constructors, only : native_chebyt => chebyt
    use scifort_orthogonal_constructors, only : native_chebyu => chebyu
    use scifort_orthogonal_constructors, only : native_chebyc => chebyc
    use scifort_orthogonal_constructors, only : native_chebys => chebys
    use scifort_orthogonal_constructors, only : native_sh_legendre => sh_legendre
    use scifort_orthogonal_constructors, only : native_sh_jacobi => sh_jacobi
    use scifort_orthogonal_constructors, only : native_sh_chebyt => sh_chebyt
    use scifort_orthogonal_constructors, only : native_sh_chebyu => sh_chebyu
    implicit none
    private
    public :: values_legendre
    public :: values_jacobi
    public :: values_gegenbauer
    public :: values_laguerre
    public :: values_genlaguerre
    public :: values_hermite
    public :: values_hermitenorm
    public :: values_chebyt
    public :: values_chebyu
    public :: values_chebyc
    public :: values_chebys
    public :: values_sh_legendre
    public :: values_sh_jacobi
    public :: values_sh_chebyt
    public :: values_sh_chebyu
contains

    pure subroutine values_legendre(n, monic, coefficients, status)
        !! Return existing legendre results with caller-owned C storage.
        !! Successful output length count = n+1.
        !! @dimension count = size(coefficients)
        !! @require count >= 1
        integer, intent(in) :: n !! polynomial degree, 0..32766
        integer, intent(in) :: monic !! 0 for native normalization; 1 for leading coefficient one
        real(dp), allocatable, intent(out) :: coefficients(:) !! shape (count); coefficients in descending powers
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 0 .or. n > 32766) return
        if (monic /= 0 .and. monic /= 1) return
        coefficients = native_legendre(n, monic /= 0)
        if (size(coefficients) /= n + 1) return
        status = 0
    end subroutine values_legendre

    pure subroutine values_jacobi(n, alpha, beta, monic, coefficients, status)
        !! Return existing jacobi results with caller-owned C storage.
        !! Successful output length count = n+1.
        !! @dimension count = size(coefficients)
        !! @require count >= 1
        integer, intent(in) :: n !! polynomial degree, 0..32766
        real(dp), intent(in) :: alpha !! finite Jacobi exponent, > -1
        real(dp), intent(in) :: beta !! finite Jacobi exponent, > -1
        integer, intent(in) :: monic !! 0 for native normalization; 1 for leading coefficient one
        real(dp), allocatable, intent(out) :: coefficients(:) !! shape (count); coefficients in descending powers
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 0 .or. n > 32766) return
        if (monic /= 0 .and. monic /= 1) return
        coefficients = native_jacobi(n, alpha, beta, monic /= 0)
        if (size(coefficients) /= n + 1) return
        status = 0
    end subroutine values_jacobi

    pure subroutine values_gegenbauer(n, alpha, monic, coefficients, status)
        !! Return existing gegenbauer results with caller-owned C storage.
        !! Successful output length count = n+1.
        !! @dimension count = size(coefficients)
        !! @require count >= 1
        integer, intent(in) :: n !! polynomial degree, 0..32766
        real(dp), intent(in) :: alpha !! finite Gegenbauer parameter, > -1/2
        integer, intent(in) :: monic !! 0 for native normalization; 1 for leading coefficient one
        real(dp), allocatable, intent(out) :: coefficients(:) !! shape (count); coefficients in descending powers
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 0 .or. n > 32766) return
        if (monic /= 0 .and. monic /= 1) return
        coefficients = native_gegenbauer(n, alpha, monic /= 0)
        if (size(coefficients) /= n + 1) return
        status = 0
    end subroutine values_gegenbauer

    pure subroutine values_laguerre(n, monic, coefficients, status)
        !! Return existing laguerre results with caller-owned C storage.
        !! Successful output length count = n+1.
        !! @dimension count = size(coefficients)
        !! @require count >= 1
        integer, intent(in) :: n !! polynomial degree, 0..32766
        integer, intent(in) :: monic !! 0 for native normalization; 1 for leading coefficient one
        real(dp), allocatable, intent(out) :: coefficients(:) !! shape (count); coefficients in descending powers
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 0 .or. n > 32766) return
        if (monic /= 0 .and. monic /= 1) return
        coefficients = native_laguerre(n, monic /= 0)
        if (size(coefficients) /= n + 1) return
        status = 0
    end subroutine values_laguerre

    pure subroutine values_genlaguerre(n, alpha, monic, coefficients, status)
        !! Return existing genlaguerre results with caller-owned C storage.
        !! Successful output length count = n+1.
        !! @dimension count = size(coefficients)
        !! @require count >= 1
        integer, intent(in) :: n !! polynomial degree, 0..32766
        real(dp), intent(in) :: alpha !! finite generalized-Laguerre exponent, > -1
        integer, intent(in) :: monic !! 0 for native normalization; 1 for leading coefficient one
        real(dp), allocatable, intent(out) :: coefficients(:) !! shape (count); coefficients in descending powers
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 0 .or. n > 32766) return
        if (monic /= 0 .and. monic /= 1) return
        coefficients = native_genlaguerre(n, alpha, monic /= 0)
        if (size(coefficients) /= n + 1) return
        status = 0
    end subroutine values_genlaguerre

    pure subroutine values_hermite(n, monic, coefficients, status)
        !! Return existing hermite results with caller-owned C storage.
        !! Successful output length count = n+1.
        !! @dimension count = size(coefficients)
        !! @require count >= 1
        integer, intent(in) :: n !! polynomial degree, 0..32766
        integer, intent(in) :: monic !! 0 for native normalization; 1 for leading coefficient one
        real(dp), allocatable, intent(out) :: coefficients(:) !! shape (count); coefficients in descending powers
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 0 .or. n > 32766) return
        if (monic /= 0 .and. monic /= 1) return
        coefficients = native_hermite(n, monic /= 0)
        if (size(coefficients) /= n + 1) return
        status = 0
    end subroutine values_hermite

    pure subroutine values_hermitenorm(n, monic, coefficients, status)
        !! Return existing hermitenorm results with caller-owned C storage.
        !! Successful output length count = n+1.
        !! @dimension count = size(coefficients)
        !! @require count >= 1
        integer, intent(in) :: n !! polynomial degree, 0..32766
        integer, intent(in) :: monic !! 0 for native normalization; 1 for leading coefficient one
        real(dp), allocatable, intent(out) :: coefficients(:) !! shape (count); coefficients in descending powers
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 0 .or. n > 32766) return
        if (monic /= 0 .and. monic /= 1) return
        coefficients = native_hermitenorm(n, monic /= 0)
        if (size(coefficients) /= n + 1) return
        status = 0
    end subroutine values_hermitenorm

    pure subroutine values_chebyt(n, monic, coefficients, status)
        !! Return existing chebyt results with caller-owned C storage.
        !! Successful output length count = n+1.
        !! @dimension count = size(coefficients)
        !! @require count >= 1
        integer, intent(in) :: n !! polynomial degree, 0..32766
        integer, intent(in) :: monic !! 0 for native normalization; 1 for leading coefficient one
        real(dp), allocatable, intent(out) :: coefficients(:) !! shape (count); coefficients in descending powers
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 0 .or. n > 32766) return
        if (monic /= 0 .and. monic /= 1) return
        coefficients = native_chebyt(n, monic /= 0)
        if (size(coefficients) /= n + 1) return
        status = 0
    end subroutine values_chebyt

    pure subroutine values_chebyu(n, monic, coefficients, status)
        !! Return existing chebyu results with caller-owned C storage.
        !! Successful output length count = n+1.
        !! @dimension count = size(coefficients)
        !! @require count >= 1
        integer, intent(in) :: n !! polynomial degree, 0..32766
        integer, intent(in) :: monic !! 0 for native normalization; 1 for leading coefficient one
        real(dp), allocatable, intent(out) :: coefficients(:) !! shape (count); coefficients in descending powers
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 0 .or. n > 32766) return
        if (monic /= 0 .and. monic /= 1) return
        coefficients = native_chebyu(n, monic /= 0)
        if (size(coefficients) /= n + 1) return
        status = 0
    end subroutine values_chebyu

    pure subroutine values_chebyc(n, monic, coefficients, status)
        !! Return existing chebyc results with caller-owned C storage.
        !! Successful output length count = n+1.
        !! @dimension count = size(coefficients)
        !! @require count >= 1
        integer, intent(in) :: n !! polynomial degree, 0..32766
        integer, intent(in) :: monic !! 0 for native normalization; 1 for leading coefficient one
        real(dp), allocatable, intent(out) :: coefficients(:) !! shape (count); coefficients in descending powers
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 0 .or. n > 32766) return
        if (monic /= 0 .and. monic /= 1) return
        coefficients = native_chebyc(n, monic /= 0)
        if (size(coefficients) /= n + 1) return
        status = 0
    end subroutine values_chebyc

    pure subroutine values_chebys(n, monic, coefficients, status)
        !! Return existing chebys results with caller-owned C storage.
        !! Successful output length count = n+1.
        !! @dimension count = size(coefficients)
        !! @require count >= 1
        integer, intent(in) :: n !! polynomial degree, 0..32766
        integer, intent(in) :: monic !! 0 for native normalization; 1 for leading coefficient one
        real(dp), allocatable, intent(out) :: coefficients(:) !! shape (count); coefficients in descending powers
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 0 .or. n > 32766) return
        if (monic /= 0 .and. monic /= 1) return
        coefficients = native_chebys(n, monic /= 0)
        if (size(coefficients) /= n + 1) return
        status = 0
    end subroutine values_chebys

    pure subroutine values_sh_legendre(n, monic, coefficients, status)
        !! Return existing sh_legendre results with caller-owned C storage.
        !! Successful output length count = n+1.
        !! @dimension count = size(coefficients)
        !! @require count >= 1
        integer, intent(in) :: n !! polynomial degree, 0..32766
        integer, intent(in) :: monic !! 0 for native normalization; 1 for leading coefficient one
        real(dp), allocatable, intent(out) :: coefficients(:) !! shape (count); coefficients in descending powers
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 0 .or. n > 32766) return
        if (monic /= 0 .and. monic /= 1) return
        coefficients = native_sh_legendre(n, monic /= 0)
        if (size(coefficients) /= n + 1) return
        status = 0
    end subroutine values_sh_legendre

    pure subroutine values_sh_jacobi(n, p, q, monic, coefficients, status)
        !! Return existing sh_jacobi results with caller-owned C storage.
        !! Successful output length count = n+1.
        !! @dimension count = size(coefficients)
        !! @require count >= 1
        integer, intent(in) :: n !! polynomial degree, 0..32766
        real(dp), intent(in) :: p !! finite shifted-Jacobi parameter, p-q > -1
        real(dp), intent(in) :: q !! finite shifted-Jacobi parameter, > 0
        integer, intent(in) :: monic !! 0 for native normalization; 1 for leading coefficient one
        real(dp), allocatable, intent(out) :: coefficients(:) !! shape (count); coefficients in descending powers
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 0 .or. n > 32766) return
        if (monic /= 0 .and. monic /= 1) return
        coefficients = native_sh_jacobi(n, p, q, monic /= 0)
        if (size(coefficients) /= n + 1) return
        status = 0
    end subroutine values_sh_jacobi

    pure subroutine values_sh_chebyt(n, monic, coefficients, status)
        !! Return existing sh_chebyt results with caller-owned C storage.
        !! Successful output length count = n+1.
        !! @dimension count = size(coefficients)
        !! @require count >= 1
        integer, intent(in) :: n !! polynomial degree, 0..32766
        integer, intent(in) :: monic !! 0 for native normalization; 1 for leading coefficient one
        real(dp), allocatable, intent(out) :: coefficients(:) !! shape (count); coefficients in descending powers
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 0 .or. n > 32766) return
        if (monic /= 0 .and. monic /= 1) return
        coefficients = native_sh_chebyt(n, monic /= 0)
        if (size(coefficients) /= n + 1) return
        status = 0
    end subroutine values_sh_chebyt

    pure subroutine values_sh_chebyu(n, monic, coefficients, status)
        !! Return existing sh_chebyu results with caller-owned C storage.
        !! Successful output length count = n+1.
        !! @dimension count = size(coefficients)
        !! @require count >= 1
        integer, intent(in) :: n !! polynomial degree, 0..32766
        integer, intent(in) :: monic !! 0 for native normalization; 1 for leading coefficient one
        real(dp), allocatable, intent(out) :: coefficients(:) !! shape (count); coefficients in descending powers
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 0 .or. n > 32766) return
        if (monic /= 0 .and. monic /= 1) return
        coefficients = native_sh_chebyu(n, monic /= 0)
        if (size(coefficients) /= n + 1) return
        status = 0
    end subroutine values_sh_chebyu

end module scifort_polynomial_coefficients_bridge
