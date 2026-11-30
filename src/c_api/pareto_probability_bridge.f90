! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_pareto_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_pareto, only : &
        native_pdf => pareto_pdf, &
        native_logpdf => pareto_logpdf, &
        native_cdf => pareto_cdf, &
        native_sf => pareto_sf, &
        native_logcdf => pareto_logcdf, &
        native_logsf => pareto_logsf, &
        native_ppf => pareto_ppf, &
        native_isf => pareto_isf
    implicit none
    private
    public :: pareto_pdf
    public :: pareto_logpdf
    public :: pareto_cdf
    public :: pareto_sf
    public :: pareto_logcdf
    public :: pareto_logsf
    public :: pareto_ppf
    public :: pareto_isf
contains

    pure elemental function pareto_pdf(x, b, loc, scale) result(y)
        !! Evaluate native pareto pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: b !! shape parameter, finite and > 0
        real(dp), intent(in) :: loc !! location shift
        real(dp), intent(in) :: scale !! scale parameter, finite and > 0
        real(dp) :: y

        y = native_pdf(x, b, loc, scale)
    end function pareto_pdf

    pure elemental function pareto_logpdf(x, b, loc, scale) result(y)
        !! Evaluate native pareto logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: b !! shape parameter, finite and > 0
        real(dp), intent(in) :: loc !! location shift
        real(dp), intent(in) :: scale !! scale parameter, finite and > 0
        real(dp) :: y

        y = native_logpdf(x, b, loc, scale)
    end function pareto_logpdf

    pure elemental function pareto_cdf(x, b, loc, scale) result(y)
        !! Evaluate native pareto cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: b !! shape parameter, finite and > 0
        real(dp), intent(in) :: loc !! location shift
        real(dp), intent(in) :: scale !! scale parameter, finite and > 0
        real(dp) :: y

        y = native_cdf(x, b, loc, scale)
    end function pareto_cdf

    pure elemental function pareto_sf(x, b, loc, scale) result(y)
        !! Evaluate native pareto sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: b !! shape parameter, finite and > 0
        real(dp), intent(in) :: loc !! location shift
        real(dp), intent(in) :: scale !! scale parameter, finite and > 0
        real(dp) :: y

        y = native_sf(x, b, loc, scale)
    end function pareto_sf

    pure elemental function pareto_logcdf(x, b, loc, scale) result(y)
        !! Evaluate native pareto logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: b !! shape parameter, finite and > 0
        real(dp), intent(in) :: loc !! location shift
        real(dp), intent(in) :: scale !! scale parameter, finite and > 0
        real(dp) :: y

        y = native_logcdf(x, b, loc, scale)
    end function pareto_logcdf

    pure elemental function pareto_logsf(x, b, loc, scale) result(y)
        !! Evaluate native pareto logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: b !! shape parameter, finite and > 0
        real(dp), intent(in) :: loc !! location shift
        real(dp), intent(in) :: scale !! scale parameter, finite and > 0
        real(dp) :: y

        y = native_logsf(x, b, loc, scale)
    end function pareto_logsf

    pure elemental function pareto_ppf(q, b, loc, scale) result(y)
        !! Evaluate native pareto ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: b !! shape parameter, finite and > 0
        real(dp), intent(in) :: loc !! location shift
        real(dp), intent(in) :: scale !! scale parameter, finite and > 0
        real(dp) :: y

        y = native_ppf(q, b, loc, scale)
    end function pareto_ppf

    pure elemental function pareto_isf(q, b, loc, scale) result(y)
        !! Evaluate native pareto isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: b !! shape parameter, finite and > 0
        real(dp), intent(in) :: loc !! location shift
        real(dp), intent(in) :: scale !! scale parameter, finite and > 0
        real(dp) :: y

        y = native_isf(q, b, loc, scale)
    end function pareto_isf
end module scifort_pareto_probability_bridge
