! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_invgauss_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_invgauss, only : &
        native_pdf => invgauss_pdf, &
        native_logpdf => invgauss_logpdf, &
        native_cdf => invgauss_cdf, &
        native_sf => invgauss_sf, &
        native_logcdf => invgauss_logcdf, &
        native_logsf => invgauss_logsf, &
        native_ppf => invgauss_ppf, &
        native_isf => invgauss_isf
    implicit none
    private
    public :: invgauss_pdf
    public :: invgauss_logpdf
    public :: invgauss_cdf
    public :: invgauss_sf
    public :: invgauss_logcdf
    public :: invgauss_logsf
    public :: invgauss_ppf
    public :: invgauss_isf
contains

    pure elemental function invgauss_pdf(x, mu, loc, scale) result(y)
        !! Evaluate native invgauss pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: mu !! positive SciPy shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, mu, loc, scale)
    end function invgauss_pdf

    pure elemental function invgauss_logpdf(x, mu, loc, scale) result(y)
        !! Evaluate native invgauss logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: mu !! positive SciPy shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, mu, loc, scale)
    end function invgauss_logpdf

    pure elemental function invgauss_cdf(x, mu, loc, scale) result(y)
        !! Evaluate native invgauss cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: mu !! positive SciPy shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, mu, loc, scale)
    end function invgauss_cdf

    pure elemental function invgauss_sf(x, mu, loc, scale) result(y)
        !! Evaluate native invgauss sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: mu !! positive SciPy shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, mu, loc, scale)
    end function invgauss_sf

    pure elemental function invgauss_logcdf(x, mu, loc, scale) result(y)
        !! Evaluate native invgauss logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: mu !! positive SciPy shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, mu, loc, scale)
    end function invgauss_logcdf

    pure elemental function invgauss_logsf(x, mu, loc, scale) result(y)
        !! Evaluate native invgauss logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: mu !! positive SciPy shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, mu, loc, scale)
    end function invgauss_logsf

    pure elemental function invgauss_ppf(q, mu, loc, scale) result(y)
        !! Evaluate native invgauss ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: mu !! positive SciPy shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, mu, loc, scale)
    end function invgauss_ppf

    pure elemental function invgauss_isf(q, mu, loc, scale) result(y)
        !! Evaluate native invgauss isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: mu !! positive SciPy shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, mu, loc, scale)
    end function invgauss_isf
end module scifort_invgauss_probability_bridge
