! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_recipinvgauss_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_recipinvgauss, only : &
        native_pdf => recipinvgauss_pdf, &
        native_logpdf => recipinvgauss_logpdf, &
        native_cdf => recipinvgauss_cdf, &
        native_sf => recipinvgauss_sf, &
        native_logcdf => recipinvgauss_logcdf, &
        native_logsf => recipinvgauss_logsf, &
        native_ppf => recipinvgauss_ppf, &
        native_isf => recipinvgauss_isf
    implicit none
    private
    public :: recipinvgauss_pdf
    public :: recipinvgauss_logpdf
    public :: recipinvgauss_cdf
    public :: recipinvgauss_sf
    public :: recipinvgauss_logcdf
    public :: recipinvgauss_logsf
    public :: recipinvgauss_ppf
    public :: recipinvgauss_isf
contains

    pure elemental function recipinvgauss_pdf(x, mu, loc, scale) result(y)
        !! Evaluate native recipinvgauss pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: mu !! positive inverse-Gaussian shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, mu, loc, scale)
    end function recipinvgauss_pdf

    pure elemental function recipinvgauss_logpdf(x, mu, loc, scale) result(y)
        !! Evaluate native recipinvgauss logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: mu !! positive inverse-Gaussian shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, mu, loc, scale)
    end function recipinvgauss_logpdf

    pure elemental function recipinvgauss_cdf(x, mu, loc, scale) result(y)
        !! Evaluate native recipinvgauss cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: mu !! positive inverse-Gaussian shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, mu, loc, scale)
    end function recipinvgauss_cdf

    pure elemental function recipinvgauss_sf(x, mu, loc, scale) result(y)
        !! Evaluate native recipinvgauss sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: mu !! positive inverse-Gaussian shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, mu, loc, scale)
    end function recipinvgauss_sf

    pure elemental function recipinvgauss_logcdf(x, mu, loc, scale) result(y)
        !! Evaluate native recipinvgauss logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: mu !! positive inverse-Gaussian shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, mu, loc, scale)
    end function recipinvgauss_logcdf

    pure elemental function recipinvgauss_logsf(x, mu, loc, scale) result(y)
        !! Evaluate native recipinvgauss logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: mu !! positive inverse-Gaussian shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, mu, loc, scale)
    end function recipinvgauss_logsf

    pure elemental function recipinvgauss_ppf(q, mu, loc, scale) result(y)
        !! Evaluate native recipinvgauss ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: mu !! positive inverse-Gaussian shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, mu, loc, scale)
    end function recipinvgauss_ppf

    pure elemental function recipinvgauss_isf(q, mu, loc, scale) result(y)
        !! Evaluate native recipinvgauss isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: mu !! positive inverse-Gaussian shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, mu, loc, scale)
    end function recipinvgauss_isf
end module scifort_recipinvgauss_probability_bridge
