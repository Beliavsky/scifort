! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_weibull_max_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_weibull_max, only : &
        native_pdf => weibull_max_pdf, &
        native_logpdf => weibull_max_logpdf, &
        native_cdf => weibull_max_cdf, &
        native_sf => weibull_max_sf, &
        native_logcdf => weibull_max_logcdf, &
        native_logsf => weibull_max_logsf, &
        native_ppf => weibull_max_ppf, &
        native_isf => weibull_max_isf
    implicit none
    private
    public :: weibull_max_pdf
    public :: weibull_max_logpdf
    public :: weibull_max_cdf
    public :: weibull_max_sf
    public :: weibull_max_logcdf
    public :: weibull_max_logsf
    public :: weibull_max_ppf
    public :: weibull_max_isf
contains

    pure elemental function weibull_max_pdf(x, c, loc, scale) result(y)
        !! Evaluate native weibull_max pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! upper support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, c, loc, scale)
    end function weibull_max_pdf

    pure elemental function weibull_max_logpdf(x, c, loc, scale) result(y)
        !! Evaluate native weibull_max logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! upper support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, c, loc, scale)
    end function weibull_max_logpdf

    pure elemental function weibull_max_cdf(x, c, loc, scale) result(y)
        !! Evaluate native weibull_max cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! upper support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, c, loc, scale)
    end function weibull_max_cdf

    pure elemental function weibull_max_sf(x, c, loc, scale) result(y)
        !! Evaluate native weibull_max sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! upper support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, c, loc, scale)
    end function weibull_max_sf

    pure elemental function weibull_max_logcdf(x, c, loc, scale) result(y)
        !! Evaluate native weibull_max logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! upper support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, c, loc, scale)
    end function weibull_max_logcdf

    pure elemental function weibull_max_logsf(x, c, loc, scale) result(y)
        !! Evaluate native weibull_max logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! upper support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, c, loc, scale)
    end function weibull_max_logsf

    pure elemental function weibull_max_ppf(q, c, loc, scale) result(y)
        !! Evaluate native weibull_max ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! upper support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, c, loc, scale)
    end function weibull_max_ppf

    pure elemental function weibull_max_isf(q, c, loc, scale) result(y)
        !! Evaluate native weibull_max isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! upper support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, c, loc, scale)
    end function weibull_max_isf
end module scifort_weibull_max_probability_bridge
