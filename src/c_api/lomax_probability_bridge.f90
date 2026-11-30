! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_lomax_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_lomax, only : &
        native_pdf => lomax_pdf, &
        native_logpdf => lomax_logpdf, &
        native_cdf => lomax_cdf, &
        native_sf => lomax_sf, &
        native_logcdf => lomax_logcdf, &
        native_logsf => lomax_logsf, &
        native_ppf => lomax_ppf, &
        native_isf => lomax_isf
    implicit none
    private
    public :: lomax_pdf
    public :: lomax_logpdf
    public :: lomax_cdf
    public :: lomax_sf
    public :: lomax_logcdf
    public :: lomax_logsf
    public :: lomax_ppf
    public :: lomax_isf
contains

    pure elemental function lomax_pdf(x, c, loc, scale) result(y)
        !! Evaluate native lomax pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: c !! shape parameter, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, c, loc, scale)
    end function lomax_pdf

    pure elemental function lomax_logpdf(x, c, loc, scale) result(y)
        !! Evaluate native lomax logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: c !! shape parameter, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, c, loc, scale)
    end function lomax_logpdf

    pure elemental function lomax_cdf(x, c, loc, scale) result(y)
        !! Evaluate native lomax cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: c !! shape parameter, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, c, loc, scale)
    end function lomax_cdf

    pure elemental function lomax_sf(x, c, loc, scale) result(y)
        !! Evaluate native lomax sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: c !! shape parameter, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, c, loc, scale)
    end function lomax_sf

    pure elemental function lomax_logcdf(x, c, loc, scale) result(y)
        !! Evaluate native lomax logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: c !! shape parameter, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, c, loc, scale)
    end function lomax_logcdf

    pure elemental function lomax_logsf(x, c, loc, scale) result(y)
        !! Evaluate native lomax logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: c !! shape parameter, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, c, loc, scale)
    end function lomax_logsf

    pure elemental function lomax_ppf(q, c, loc, scale) result(y)
        !! Evaluate native lomax ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: c !! shape parameter, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, c, loc, scale)
    end function lomax_ppf

    pure elemental function lomax_isf(q, c, loc, scale) result(y)
        !! Evaluate native lomax isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: c !! shape parameter, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, c, loc, scale)
    end function lomax_isf
end module scifort_lomax_probability_bridge
