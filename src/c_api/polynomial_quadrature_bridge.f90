! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_polynomial_quadrature_bridge
    !! Checked transport for existing orthogonal-polynomial numerical routines.
    use scifort_kinds, only : dp
    use scifort_orthogonal_roots, only : native_roots_legendre => roots_legendre
    use scifort_orthogonal_roots, only : native_roots_jacobi => roots_jacobi
    use scifort_orthogonal_roots, only : native_roots_gegenbauer => roots_gegenbauer
    use scifort_orthogonal_roots, only : native_roots_laguerre => roots_laguerre
    use scifort_orthogonal_roots, only : native_roots_genlaguerre => roots_genlaguerre
    use scifort_orthogonal_roots, only : native_roots_hermite => roots_hermite
    use scifort_orthogonal_roots, only : native_roots_hermitenorm => roots_hermitenorm
    use scifort_orthogonal_roots, only : native_roots_chebyt => roots_chebyt
    use scifort_orthogonal_roots, only : native_roots_chebyu => roots_chebyu
    use scifort_orthogonal_roots, only : native_roots_chebyc => roots_chebyc
    use scifort_orthogonal_roots, only : native_roots_chebys => roots_chebys
    use scifort_orthogonal_roots, only : native_roots_sh_legendre => roots_sh_legendre
    use scifort_orthogonal_roots, only : native_roots_sh_jacobi => roots_sh_jacobi
    use scifort_orthogonal_roots, only : native_roots_sh_chebyt => roots_sh_chebyt
    use scifort_orthogonal_roots, only : native_roots_sh_chebyu => roots_sh_chebyu
    implicit none
    private
    public :: values_roots_legendre
    public :: values_roots_jacobi
    public :: values_roots_gegenbauer
    public :: values_roots_laguerre
    public :: values_roots_genlaguerre
    public :: values_roots_hermite
    public :: values_roots_hermitenorm
    public :: values_roots_chebyt
    public :: values_roots_chebyu
    public :: values_roots_chebyc
    public :: values_roots_chebys
    public :: values_roots_sh_legendre
    public :: values_roots_sh_jacobi
    public :: values_roots_sh_chebyt
    public :: values_roots_sh_chebyu
contains

    pure subroutine values_roots_legendre(n, nodes, weights, mu, status)
        !! Return existing roots_legendre results with caller-owned C storage.
        !! Successful output length count = n.
        !! @dimension count = size(nodes)
        !! @require count >= 1
        integer, intent(in) :: n !! quadrature order, 1..32766
        real(dp), allocatable, intent(out) :: nodes(:) !! shape (count); ascending quadrature nodes
        real(dp), allocatable, intent(out) :: weights(:) !! shape (count); corresponding quadrature weights
        real(dp), intent(out) :: mu !! native total weight; may be nonfinite for extreme parameters
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 1 .or. n > 32766) return
        call native_roots_legendre(n, nodes, weights, mu, status)
    end subroutine values_roots_legendre

    pure subroutine values_roots_jacobi(n, alpha, beta, nodes, weights, mu, status)
        !! Return existing roots_jacobi results with caller-owned C storage.
        !! Successful output length count = n.
        !! @dimension count = size(nodes)
        !! @require count >= 1
        integer, intent(in) :: n !! quadrature order, 1..32766
        real(dp), intent(in) :: alpha !! finite Jacobi exponent, > -1
        real(dp), intent(in) :: beta !! finite Jacobi exponent, > -1
        real(dp), allocatable, intent(out) :: nodes(:) !! shape (count); ascending quadrature nodes
        real(dp), allocatable, intent(out) :: weights(:) !! shape (count); corresponding quadrature weights
        real(dp), intent(out) :: mu !! native total weight; may be nonfinite for extreme parameters
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 1 .or. n > 32766) return
        call native_roots_jacobi(n, alpha, beta, nodes, weights, mu, status)
    end subroutine values_roots_jacobi

    pure subroutine values_roots_gegenbauer(n, alpha, nodes, weights, mu, status)
        !! Return existing roots_gegenbauer results with caller-owned C storage.
        !! Successful output length count = n.
        !! @dimension count = size(nodes)
        !! @require count >= 1
        integer, intent(in) :: n !! quadrature order, 1..32766
        real(dp), intent(in) :: alpha !! finite Gegenbauer parameter, > -1/2
        real(dp), allocatable, intent(out) :: nodes(:) !! shape (count); ascending quadrature nodes
        real(dp), allocatable, intent(out) :: weights(:) !! shape (count); corresponding quadrature weights
        real(dp), intent(out) :: mu !! native total weight; may be nonfinite for extreme parameters
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 1 .or. n > 32766) return
        call native_roots_gegenbauer(n, alpha, nodes, weights, mu, status)
    end subroutine values_roots_gegenbauer

    pure subroutine values_roots_laguerre(n, nodes, weights, mu, status)
        !! Return existing roots_laguerre results with caller-owned C storage.
        !! Successful output length count = n.
        !! @dimension count = size(nodes)
        !! @require count >= 1
        integer, intent(in) :: n !! quadrature order, 1..32766
        real(dp), allocatable, intent(out) :: nodes(:) !! shape (count); ascending quadrature nodes
        real(dp), allocatable, intent(out) :: weights(:) !! shape (count); corresponding quadrature weights
        real(dp), intent(out) :: mu !! native total weight; may be nonfinite for extreme parameters
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 1 .or. n > 32766) return
        call native_roots_laguerre(n, nodes, weights, mu, status)
    end subroutine values_roots_laguerre

    pure subroutine values_roots_genlaguerre(n, alpha, nodes, weights, mu, status)
        !! Return existing roots_genlaguerre results with caller-owned C storage.
        !! Successful output length count = n.
        !! @dimension count = size(nodes)
        !! @require count >= 1
        integer, intent(in) :: n !! quadrature order, 1..32766
        real(dp), intent(in) :: alpha !! finite generalized-Laguerre exponent, > -1
        real(dp), allocatable, intent(out) :: nodes(:) !! shape (count); ascending quadrature nodes
        real(dp), allocatable, intent(out) :: weights(:) !! shape (count); corresponding quadrature weights
        real(dp), intent(out) :: mu !! native total weight; may be nonfinite for extreme parameters
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 1 .or. n > 32766) return
        call native_roots_genlaguerre(n, alpha, nodes, weights, mu, status)
    end subroutine values_roots_genlaguerre

    pure subroutine values_roots_hermite(n, nodes, weights, mu, status)
        !! Return existing roots_hermite results with caller-owned C storage.
        !! Successful output length count = n.
        !! @dimension count = size(nodes)
        !! @require count >= 1
        integer, intent(in) :: n !! quadrature order, 1..32766
        real(dp), allocatable, intent(out) :: nodes(:) !! shape (count); ascending quadrature nodes
        real(dp), allocatable, intent(out) :: weights(:) !! shape (count); corresponding quadrature weights
        real(dp), intent(out) :: mu !! native total weight; may be nonfinite for extreme parameters
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 1 .or. n > 32766) return
        call native_roots_hermite(n, nodes, weights, mu, status)
    end subroutine values_roots_hermite

    pure subroutine values_roots_hermitenorm(n, nodes, weights, mu, status)
        !! Return existing roots_hermitenorm results with caller-owned C storage.
        !! Successful output length count = n.
        !! @dimension count = size(nodes)
        !! @require count >= 1
        integer, intent(in) :: n !! quadrature order, 1..32766
        real(dp), allocatable, intent(out) :: nodes(:) !! shape (count); ascending quadrature nodes
        real(dp), allocatable, intent(out) :: weights(:) !! shape (count); corresponding quadrature weights
        real(dp), intent(out) :: mu !! native total weight; may be nonfinite for extreme parameters
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 1 .or. n > 32766) return
        call native_roots_hermitenorm(n, nodes, weights, mu, status)
    end subroutine values_roots_hermitenorm

    pure subroutine values_roots_chebyt(n, nodes, weights, mu, status)
        !! Return existing roots_chebyt results with caller-owned C storage.
        !! Successful output length count = n.
        !! @dimension count = size(nodes)
        !! @require count >= 1
        integer, intent(in) :: n !! quadrature order, 1..32766
        real(dp), allocatable, intent(out) :: nodes(:) !! shape (count); ascending quadrature nodes
        real(dp), allocatable, intent(out) :: weights(:) !! shape (count); corresponding quadrature weights
        real(dp), intent(out) :: mu !! native total weight; may be nonfinite for extreme parameters
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 1 .or. n > 32766) return
        call native_roots_chebyt(n, nodes, weights, mu, status)
    end subroutine values_roots_chebyt

    pure subroutine values_roots_chebyu(n, nodes, weights, mu, status)
        !! Return existing roots_chebyu results with caller-owned C storage.
        !! Successful output length count = n.
        !! @dimension count = size(nodes)
        !! @require count >= 1
        integer, intent(in) :: n !! quadrature order, 1..32766
        real(dp), allocatable, intent(out) :: nodes(:) !! shape (count); ascending quadrature nodes
        real(dp), allocatable, intent(out) :: weights(:) !! shape (count); corresponding quadrature weights
        real(dp), intent(out) :: mu !! native total weight; may be nonfinite for extreme parameters
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 1 .or. n > 32766) return
        call native_roots_chebyu(n, nodes, weights, mu, status)
    end subroutine values_roots_chebyu

    pure subroutine values_roots_chebyc(n, nodes, weights, mu, status)
        !! Return existing roots_chebyc results with caller-owned C storage.
        !! Successful output length count = n.
        !! @dimension count = size(nodes)
        !! @require count >= 1
        integer, intent(in) :: n !! quadrature order, 1..32766
        real(dp), allocatable, intent(out) :: nodes(:) !! shape (count); ascending quadrature nodes
        real(dp), allocatable, intent(out) :: weights(:) !! shape (count); corresponding quadrature weights
        real(dp), intent(out) :: mu !! native total weight; may be nonfinite for extreme parameters
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 1 .or. n > 32766) return
        call native_roots_chebyc(n, nodes, weights, mu, status)
    end subroutine values_roots_chebyc

    pure subroutine values_roots_chebys(n, nodes, weights, mu, status)
        !! Return existing roots_chebys results with caller-owned C storage.
        !! Successful output length count = n.
        !! @dimension count = size(nodes)
        !! @require count >= 1
        integer, intent(in) :: n !! quadrature order, 1..32766
        real(dp), allocatable, intent(out) :: nodes(:) !! shape (count); ascending quadrature nodes
        real(dp), allocatable, intent(out) :: weights(:) !! shape (count); corresponding quadrature weights
        real(dp), intent(out) :: mu !! native total weight; may be nonfinite for extreme parameters
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 1 .or. n > 32766) return
        call native_roots_chebys(n, nodes, weights, mu, status)
    end subroutine values_roots_chebys

    pure subroutine values_roots_sh_legendre(n, nodes, weights, mu, status)
        !! Return existing roots_sh_legendre results with caller-owned C storage.
        !! Successful output length count = n.
        !! @dimension count = size(nodes)
        !! @require count >= 1
        integer, intent(in) :: n !! quadrature order, 1..32766
        real(dp), allocatable, intent(out) :: nodes(:) !! shape (count); ascending quadrature nodes
        real(dp), allocatable, intent(out) :: weights(:) !! shape (count); corresponding quadrature weights
        real(dp), intent(out) :: mu !! native total weight; may be nonfinite for extreme parameters
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 1 .or. n > 32766) return
        call native_roots_sh_legendre(n, nodes, weights, mu, status)
    end subroutine values_roots_sh_legendre

    pure subroutine values_roots_sh_jacobi(n, p, q, nodes, weights, mu, status)
        !! Return existing roots_sh_jacobi results with caller-owned C storage.
        !! Successful output length count = n.
        !! @dimension count = size(nodes)
        !! @require count >= 1
        integer, intent(in) :: n !! quadrature order, 1..32766
        real(dp), intent(in) :: p !! finite shifted-Jacobi parameter, p-q > -1
        real(dp), intent(in) :: q !! finite shifted-Jacobi parameter, > 0
        real(dp), allocatable, intent(out) :: nodes(:) !! shape (count); ascending quadrature nodes
        real(dp), allocatable, intent(out) :: weights(:) !! shape (count); corresponding quadrature weights
        real(dp), intent(out) :: mu !! native total weight; may be nonfinite for extreme parameters
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 1 .or. n > 32766) return
        call native_roots_sh_jacobi(n, p, q, nodes, weights, mu, status)
    end subroutine values_roots_sh_jacobi

    pure subroutine values_roots_sh_chebyt(n, nodes, weights, mu, status)
        !! Return existing roots_sh_chebyt results with caller-owned C storage.
        !! Successful output length count = n.
        !! @dimension count = size(nodes)
        !! @require count >= 1
        integer, intent(in) :: n !! quadrature order, 1..32766
        real(dp), allocatable, intent(out) :: nodes(:) !! shape (count); ascending quadrature nodes
        real(dp), allocatable, intent(out) :: weights(:) !! shape (count); corresponding quadrature weights
        real(dp), intent(out) :: mu !! native total weight; may be nonfinite for extreme parameters
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 1 .or. n > 32766) return
        call native_roots_sh_chebyt(n, nodes, weights, mu, status)
    end subroutine values_roots_sh_chebyt

    pure subroutine values_roots_sh_chebyu(n, nodes, weights, mu, status)
        !! Return existing roots_sh_chebyu results with caller-owned C storage.
        !! Successful output length count = n.
        !! @dimension count = size(nodes)
        !! @require count >= 1
        integer, intent(in) :: n !! quadrature order, 1..32766
        real(dp), allocatable, intent(out) :: nodes(:) !! shape (count); ascending quadrature nodes
        real(dp), allocatable, intent(out) :: weights(:) !! shape (count); corresponding quadrature weights
        real(dp), intent(out) :: mu !! native total weight; may be nonfinite for extreme parameters
        integer, intent(out) :: status !! 0 success; 1 invalid request; 2 native numerical failure; 3 output shape error

        status = 1
        if (n < 1 .or. n > 32766) return
        call native_roots_sh_chebyu(n, nodes, weights, mu, status)
    end subroutine values_roots_sh_chebyu

end module scifort_polynomial_quadrature_bridge
