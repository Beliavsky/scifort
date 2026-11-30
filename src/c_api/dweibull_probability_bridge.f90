! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_dweibull_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_dweibull, only : &
        native_pdf => dweibull_pdf, &
        native_logpdf => dweibull_logpdf, &
        native_cdf => dweibull_cdf, &
        native_sf => dweibull_sf, &
        native_logcdf => dweibull_logcdf, &
        native_logsf => dweibull_logsf, &
        native_ppf => dweibull_ppf, &
        native_isf => dweibull_isf
    implicit none
    private
    public :: dweibull_pdf
    public :: dweibull_logpdf
    public :: dweibull_cdf
    public :: dweibull_sf
    public :: dweibull_logcdf
    public :: dweibull_logsf
    public :: dweibull_ppf
    public :: dweibull_isf
contains

    pure elemental function dweibull_pdf(x, c, loc, scale) result(y)
        !! Evaluate native dweibull pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, c, loc, scale)
    end function dweibull_pdf

    pure elemental function dweibull_logpdf(x, c, loc, scale) result(y)
        !! Evaluate native dweibull logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, c, loc, scale)
    end function dweibull_logpdf

    pure elemental function dweibull_cdf(x, c, loc, scale) result(y)
        !! Evaluate native dweibull cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, c, loc, scale)
    end function dweibull_cdf

    pure elemental function dweibull_sf(x, c, loc, scale) result(y)
        !! Evaluate native dweibull sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, c, loc, scale)
    end function dweibull_sf

    pure elemental function dweibull_logcdf(x, c, loc, scale) result(y)
        !! Evaluate native dweibull logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, c, loc, scale)
    end function dweibull_logcdf

    pure elemental function dweibull_logsf(x, c, loc, scale) result(y)
        !! Evaluate native dweibull logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, c, loc, scale)
    end function dweibull_logsf

    pure elemental function dweibull_ppf(q, c, loc, scale) result(y)
        !! Evaluate native dweibull ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, c, loc, scale)
    end function dweibull_ppf

    pure elemental function dweibull_isf(q, c, loc, scale) result(y)
        !! Evaluate native dweibull isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, c, loc, scale)
    end function dweibull_isf
end module scifort_dweibull_probability_bridge
