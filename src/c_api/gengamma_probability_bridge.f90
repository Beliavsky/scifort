! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_gengamma_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_gengamma, only : &
        native_pdf => gengamma_pdf, &
        native_logpdf => gengamma_logpdf, &
        native_cdf => gengamma_cdf, &
        native_sf => gengamma_sf, &
        native_logcdf => gengamma_logcdf, &
        native_logsf => gengamma_logsf, &
        native_ppf => gengamma_ppf, &
        native_isf => gengamma_isf
    implicit none
    private
    public :: gengamma_pdf
    public :: gengamma_logpdf
    public :: gengamma_cdf
    public :: gengamma_sf
    public :: gengamma_logcdf
    public :: gengamma_logsf
    public :: gengamma_ppf
    public :: gengamma_isf
contains

    pure elemental function gengamma_pdf(x, a, c, loc, scale) result(y)
        !! Evaluate native gengamma pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: a !! positive finite gamma-shape parameter
        real(dp), intent(in) :: c !! finite nonzero power parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, a, c, loc, scale)
    end function gengamma_pdf

    pure elemental function gengamma_logpdf(x, a, c, loc, scale) result(y)
        !! Evaluate native gengamma logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: a !! positive finite gamma-shape parameter
        real(dp), intent(in) :: c !! finite nonzero power parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, a, c, loc, scale)
    end function gengamma_logpdf

    pure elemental function gengamma_cdf(x, a, c, loc, scale) result(y)
        !! Evaluate native gengamma cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: a !! positive finite gamma-shape parameter
        real(dp), intent(in) :: c !! finite nonzero power parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, a, c, loc, scale)
    end function gengamma_cdf

    pure elemental function gengamma_sf(x, a, c, loc, scale) result(y)
        !! Evaluate native gengamma sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: a !! positive finite gamma-shape parameter
        real(dp), intent(in) :: c !! finite nonzero power parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, a, c, loc, scale)
    end function gengamma_sf

    pure elemental function gengamma_logcdf(x, a, c, loc, scale) result(y)
        !! Evaluate native gengamma logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: a !! positive finite gamma-shape parameter
        real(dp), intent(in) :: c !! finite nonzero power parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, a, c, loc, scale)
    end function gengamma_logcdf

    pure elemental function gengamma_logsf(x, a, c, loc, scale) result(y)
        !! Evaluate native gengamma logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: a !! positive finite gamma-shape parameter
        real(dp), intent(in) :: c !! finite nonzero power parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, a, c, loc, scale)
    end function gengamma_logsf

    pure elemental function gengamma_ppf(q, a, c, loc, scale) result(y)
        !! Evaluate native gengamma ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: a !! positive finite gamma-shape parameter
        real(dp), intent(in) :: c !! finite nonzero power parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, a, c, loc, scale)
    end function gengamma_ppf

    pure elemental function gengamma_isf(q, a, c, loc, scale) result(y)
        !! Evaluate native gengamma isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: a !! positive finite gamma-shape parameter
        real(dp), intent(in) :: c !! finite nonzero power parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, a, c, loc, scale)
    end function gengamma_isf
end module scifort_gengamma_probability_bridge
