! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_powerlaw_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_powerlaw, only : &
        native_pdf => powerlaw_pdf, &
        native_logpdf => powerlaw_logpdf, &
        native_cdf => powerlaw_cdf, &
        native_sf => powerlaw_sf, &
        native_logcdf => powerlaw_logcdf, &
        native_logsf => powerlaw_logsf, &
        native_ppf => powerlaw_ppf, &
        native_isf => powerlaw_isf
    implicit none
    private
    public :: powerlaw_pdf
    public :: powerlaw_logpdf
    public :: powerlaw_cdf
    public :: powerlaw_sf
    public :: powerlaw_logcdf
    public :: powerlaw_logsf
    public :: powerlaw_ppf
    public :: powerlaw_isf
contains

    pure elemental function powerlaw_pdf(x, a, loc, scale) result(y)
        !! Evaluate native powerlaw pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: a !! finite positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! support width, finite and > 0
        real(dp) :: y

        y = native_pdf(x, a, loc, scale)
    end function powerlaw_pdf

    pure elemental function powerlaw_logpdf(x, a, loc, scale) result(y)
        !! Evaluate native powerlaw logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: a !! finite positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! support width, finite and > 0
        real(dp) :: y

        y = native_logpdf(x, a, loc, scale)
    end function powerlaw_logpdf

    pure elemental function powerlaw_cdf(x, a, loc, scale) result(y)
        !! Evaluate native powerlaw cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: a !! finite positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! support width, finite and > 0
        real(dp) :: y

        y = native_cdf(x, a, loc, scale)
    end function powerlaw_cdf

    pure elemental function powerlaw_sf(x, a, loc, scale) result(y)
        !! Evaluate native powerlaw sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: a !! finite positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! support width, finite and > 0
        real(dp) :: y

        y = native_sf(x, a, loc, scale)
    end function powerlaw_sf

    pure elemental function powerlaw_logcdf(x, a, loc, scale) result(y)
        !! Evaluate native powerlaw logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: a !! finite positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! support width, finite and > 0
        real(dp) :: y

        y = native_logcdf(x, a, loc, scale)
    end function powerlaw_logcdf

    pure elemental function powerlaw_logsf(x, a, loc, scale) result(y)
        !! Evaluate native powerlaw logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: a !! finite positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! support width, finite and > 0
        real(dp) :: y

        y = native_logsf(x, a, loc, scale)
    end function powerlaw_logsf

    pure elemental function powerlaw_ppf(q, a, loc, scale) result(y)
        !! Evaluate native powerlaw ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: a !! finite positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! support width, finite and > 0
        real(dp) :: y

        y = native_ppf(q, a, loc, scale)
    end function powerlaw_ppf

    pure elemental function powerlaw_isf(q, a, loc, scale) result(y)
        !! Evaluate native powerlaw isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: a !! finite positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! support width, finite and > 0
        real(dp) :: y

        y = native_isf(q, a, loc, scale)
    end function powerlaw_isf
end module scifort_powerlaw_probability_bridge
