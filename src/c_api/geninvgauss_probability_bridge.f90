! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_geninvgauss_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_geninvgauss, only : &
        native_pdf => geninvgauss_pdf, &
        native_logpdf => geninvgauss_logpdf, &
        native_cdf => geninvgauss_cdf, &
        native_sf => geninvgauss_sf, &
        native_logcdf => geninvgauss_logcdf, &
        native_logsf => geninvgauss_logsf, &
        native_ppf => geninvgauss_ppf, &
        native_isf => geninvgauss_isf
    implicit none
    private
    public :: geninvgauss_pdf
    public :: geninvgauss_logpdf
    public :: geninvgauss_cdf
    public :: geninvgauss_sf
    public :: geninvgauss_logcdf
    public :: geninvgauss_logsf
    public :: geninvgauss_ppf
    public :: geninvgauss_isf
contains

    pure elemental function geninvgauss_pdf(x, p, b, loc, scale) result(y)
        !! Evaluate native geninvgauss pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: p !! real shape parameter
        real(dp), intent(in) :: b !! strictly positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, p, b, loc, scale)
    end function geninvgauss_pdf

    pure elemental function geninvgauss_logpdf(x, p, b, loc, scale) result(y)
        !! Evaluate native geninvgauss logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: p !! real shape parameter
        real(dp), intent(in) :: b !! strictly positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, p, b, loc, scale)
    end function geninvgauss_logpdf

    pure elemental function geninvgauss_cdf(x, p, b, loc, scale) result(y)
        !! Evaluate native geninvgauss cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of lower-tail probability P(X <= x)
        real(dp), intent(in) :: p !! real shape parameter
        real(dp), intent(in) :: b !! strictly positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, p, b, loc, scale)
    end function geninvgauss_cdf

    pure elemental function geninvgauss_sf(x, p, b, loc, scale) result(y)
        !! Evaluate native geninvgauss sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of upper-tail probability P(X > x)
        real(dp), intent(in) :: p !! real shape parameter
        real(dp), intent(in) :: b !! strictly positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, p, b, loc, scale)
    end function geninvgauss_sf

    pure elemental function geninvgauss_logcdf(x, p, b, loc, scale) result(y)
        !! Evaluate native geninvgauss logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: p !! real shape parameter
        real(dp), intent(in) :: b !! strictly positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, p, b, loc, scale)
    end function geninvgauss_logcdf

    pure elemental function geninvgauss_logsf(x, p, b, loc, scale) result(y)
        !! Evaluate native geninvgauss logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: p !! real shape parameter
        real(dp), intent(in) :: b !! strictly positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, p, b, loc, scale)
    end function geninvgauss_logsf

    pure elemental function geninvgauss_ppf(q, p, b, loc, scale) result(y)
        !! Evaluate native geninvgauss ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: p !! real shape parameter
        real(dp), intent(in) :: b !! strictly positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, p, b, loc, scale)
    end function geninvgauss_ppf

    pure elemental function geninvgauss_isf(q, p, b, loc, scale) result(y)
        !! Evaluate native geninvgauss isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: p !! real shape parameter
        real(dp), intent(in) :: b !! strictly positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, p, b, loc, scale)
    end function geninvgauss_isf
end module scifort_geninvgauss_probability_bridge
