! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_invgamma_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_invgamma, only : &
        native_pdf => invgamma_pdf, &
        native_logpdf => invgamma_logpdf, &
        native_cdf => invgamma_cdf, &
        native_sf => invgamma_sf, &
        native_logcdf => invgamma_logcdf, &
        native_logsf => invgamma_logsf, &
        native_ppf => invgamma_ppf, &
        native_isf => invgamma_isf
    implicit none
    private
    public :: invgamma_pdf
    public :: invgamma_logpdf
    public :: invgamma_cdf
    public :: invgamma_sf
    public :: invgamma_logcdf
    public :: invgamma_logsf
    public :: invgamma_ppf
    public :: invgamma_isf
contains

    pure elemental function invgamma_pdf(x, a, loc, scale) result(y)
        !! Evaluate native invgamma pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: a !! shape parameter, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, a, loc, scale)
    end function invgamma_pdf

    pure elemental function invgamma_logpdf(x, a, loc, scale) result(y)
        !! Evaluate native invgamma logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: a !! shape parameter, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, a, loc, scale)
    end function invgamma_logpdf

    pure elemental function invgamma_cdf(x, a, loc, scale) result(y)
        !! Evaluate native invgamma cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: a !! shape parameter, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, a, loc, scale)
    end function invgamma_cdf

    pure elemental function invgamma_sf(x, a, loc, scale) result(y)
        !! Evaluate native invgamma sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: a !! shape parameter, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, a, loc, scale)
    end function invgamma_sf

    pure elemental function invgamma_logcdf(x, a, loc, scale) result(y)
        !! Evaluate native invgamma logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: a !! shape parameter, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, a, loc, scale)
    end function invgamma_logcdf

    pure elemental function invgamma_logsf(x, a, loc, scale) result(y)
        !! Evaluate native invgamma logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: a !! shape parameter, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, a, loc, scale)
    end function invgamma_logsf

    pure elemental function invgamma_ppf(q, a, loc, scale) result(y)
        !! Evaluate native invgamma ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: a !! shape parameter, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, a, loc, scale)
    end function invgamma_ppf

    pure elemental function invgamma_isf(q, a, loc, scale) result(y)
        !! Evaluate native invgamma isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: a !! shape parameter, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, a, loc, scale)
    end function invgamma_isf
end module scifort_invgamma_probability_bridge
