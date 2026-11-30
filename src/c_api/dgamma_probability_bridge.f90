! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_dgamma_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_dgamma, only : &
        native_pdf => dgamma_pdf, &
        native_logpdf => dgamma_logpdf, &
        native_cdf => dgamma_cdf, &
        native_sf => dgamma_sf, &
        native_logcdf => dgamma_logcdf, &
        native_logsf => dgamma_logsf, &
        native_ppf => dgamma_ppf, &
        native_isf => dgamma_isf
    implicit none
    private
    public :: dgamma_pdf
    public :: dgamma_logpdf
    public :: dgamma_cdf
    public :: dgamma_sf
    public :: dgamma_logcdf
    public :: dgamma_logsf
    public :: dgamma_ppf
    public :: dgamma_isf
contains

    pure elemental function dgamma_pdf(x, a, loc, scale) result(y)
        !! Evaluate native dgamma pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: a !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, a, loc, scale)
    end function dgamma_pdf

    pure elemental function dgamma_logpdf(x, a, loc, scale) result(y)
        !! Evaluate native dgamma logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: a !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, a, loc, scale)
    end function dgamma_logpdf

    pure elemental function dgamma_cdf(x, a, loc, scale) result(y)
        !! Evaluate native dgamma cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: a !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, a, loc, scale)
    end function dgamma_cdf

    pure elemental function dgamma_sf(x, a, loc, scale) result(y)
        !! Evaluate native dgamma sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: a !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, a, loc, scale)
    end function dgamma_sf

    pure elemental function dgamma_logcdf(x, a, loc, scale) result(y)
        !! Evaluate native dgamma logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: a !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, a, loc, scale)
    end function dgamma_logcdf

    pure elemental function dgamma_logsf(x, a, loc, scale) result(y)
        !! Evaluate native dgamma logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: a !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, a, loc, scale)
    end function dgamma_logsf

    pure elemental function dgamma_ppf(q, a, loc, scale) result(y)
        !! Evaluate native dgamma ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: a !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, a, loc, scale)
    end function dgamma_ppf

    pure elemental function dgamma_isf(q, a, loc, scale) result(y)
        !! Evaluate native dgamma isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: a !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, a, loc, scale)
    end function dgamma_isf
end module scifort_dgamma_probability_bridge
