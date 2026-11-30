! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_dpareto_lognorm_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_dpareto_lognorm, only : &
        native_pdf => dpareto_lognorm_pdf, &
        native_logpdf => dpareto_lognorm_logpdf, &
        native_cdf => dpareto_lognorm_cdf, &
        native_sf => dpareto_lognorm_sf, &
        native_logcdf => dpareto_lognorm_logcdf, &
        native_logsf => dpareto_lognorm_logsf, &
        native_ppf => dpareto_lognorm_ppf, &
        native_isf => dpareto_lognorm_isf
    implicit none
    private
    public :: dpareto_lognorm_pdf
    public :: dpareto_lognorm_logpdf
    public :: dpareto_lognorm_cdf
    public :: dpareto_lognorm_sf
    public :: dpareto_lognorm_logcdf
    public :: dpareto_lognorm_logsf
    public :: dpareto_lognorm_ppf
    public :: dpareto_lognorm_isf
contains

    pure elemental function dpareto_lognorm_pdf(x, u, s, a, b, loc, scale) result(y)
        !! Evaluate native dpareto_lognorm pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: u !! finite lognormal location shape parameter
        real(dp), intent(in) :: s !! positive lognormal scale shape parameter
        real(dp), intent(in) :: a !! positive upper-Pareto shape parameter
        real(dp), intent(in) :: b !! positive lower-Pareto shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive outer scale
        real(dp) :: y

        y = native_pdf(x, u, s, a, b, loc, scale)
    end function dpareto_lognorm_pdf

    pure elemental function dpareto_lognorm_logpdf(x, u, s, a, b, loc, scale) result(y)
        !! Evaluate native dpareto_lognorm logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: u !! finite lognormal location shape parameter
        real(dp), intent(in) :: s !! positive lognormal scale shape parameter
        real(dp), intent(in) :: a !! positive upper-Pareto shape parameter
        real(dp), intent(in) :: b !! positive lower-Pareto shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive outer scale
        real(dp) :: y

        y = native_logpdf(x, u, s, a, b, loc, scale)
    end function dpareto_lognorm_logpdf

    pure elemental function dpareto_lognorm_cdf(x, u, s, a, b, loc, scale) result(y)
        !! Evaluate native dpareto_lognorm cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: u !! finite lognormal location shape parameter
        real(dp), intent(in) :: s !! positive lognormal scale shape parameter
        real(dp), intent(in) :: a !! positive upper-Pareto shape parameter
        real(dp), intent(in) :: b !! positive lower-Pareto shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive outer scale
        real(dp) :: y

        y = native_cdf(x, u, s, a, b, loc, scale)
    end function dpareto_lognorm_cdf

    pure elemental function dpareto_lognorm_sf(x, u, s, a, b, loc, scale) result(y)
        !! Evaluate native dpareto_lognorm sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: u !! finite lognormal location shape parameter
        real(dp), intent(in) :: s !! positive lognormal scale shape parameter
        real(dp), intent(in) :: a !! positive upper-Pareto shape parameter
        real(dp), intent(in) :: b !! positive lower-Pareto shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive outer scale
        real(dp) :: y

        y = native_sf(x, u, s, a, b, loc, scale)
    end function dpareto_lognorm_sf

    pure elemental function dpareto_lognorm_logcdf(x, u, s, a, b, loc, scale) result(y)
        !! Evaluate native dpareto_lognorm logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: u !! finite lognormal location shape parameter
        real(dp), intent(in) :: s !! positive lognormal scale shape parameter
        real(dp), intent(in) :: a !! positive upper-Pareto shape parameter
        real(dp), intent(in) :: b !! positive lower-Pareto shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive outer scale
        real(dp) :: y

        y = native_logcdf(x, u, s, a, b, loc, scale)
    end function dpareto_lognorm_logcdf

    pure elemental function dpareto_lognorm_logsf(x, u, s, a, b, loc, scale) result(y)
        !! Evaluate native dpareto_lognorm logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: u !! finite lognormal location shape parameter
        real(dp), intent(in) :: s !! positive lognormal scale shape parameter
        real(dp), intent(in) :: a !! positive upper-Pareto shape parameter
        real(dp), intent(in) :: b !! positive lower-Pareto shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive outer scale
        real(dp) :: y

        y = native_logsf(x, u, s, a, b, loc, scale)
    end function dpareto_lognorm_logsf

    pure elemental function dpareto_lognorm_ppf(q, u, s, a, b, loc, scale) result(y)
        !! Evaluate native dpareto_lognorm ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: u !! finite lognormal location shape parameter
        real(dp), intent(in) :: s !! positive lognormal scale shape parameter
        real(dp), intent(in) :: a !! positive upper-Pareto shape parameter
        real(dp), intent(in) :: b !! positive lower-Pareto shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive outer scale
        real(dp) :: y

        y = native_ppf(q, u, s, a, b, loc, scale)
    end function dpareto_lognorm_ppf

    pure elemental function dpareto_lognorm_isf(q, u, s, a, b, loc, scale) result(y)
        !! Evaluate native dpareto_lognorm isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: u !! finite lognormal location shape parameter
        real(dp), intent(in) :: s !! positive lognormal scale shape parameter
        real(dp), intent(in) :: a !! positive upper-Pareto shape parameter
        real(dp), intent(in) :: b !! positive lower-Pareto shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive outer scale
        real(dp) :: y

        y = native_isf(q, u, s, a, b, loc, scale)
    end function dpareto_lognorm_isf
end module scifort_dpareto_lognorm_probability_bridge
