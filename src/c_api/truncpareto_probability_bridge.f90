! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_truncpareto_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_truncpareto, only : &
        native_pdf => truncpareto_pdf, &
        native_logpdf => truncpareto_logpdf, &
        native_cdf => truncpareto_cdf, &
        native_sf => truncpareto_sf, &
        native_logcdf => truncpareto_logcdf, &
        native_logsf => truncpareto_logsf, &
        native_ppf => truncpareto_ppf, &
        native_isf => truncpareto_isf
    implicit none
    private
    public :: truncpareto_pdf
    public :: truncpareto_logpdf
    public :: truncpareto_cdf
    public :: truncpareto_sf
    public :: truncpareto_logcdf
    public :: truncpareto_logsf
    public :: truncpareto_ppf
    public :: truncpareto_isf
contains

    pure elemental function truncpareto_pdf(x, b, c, loc, scale) result(y)
        !! Evaluate native truncpareto pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: b !! finite nonzero Pareto exponent
        real(dp), intent(in) :: c !! finite standardized upper endpoint greater than one
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, b, c, loc, scale)
    end function truncpareto_pdf

    pure elemental function truncpareto_logpdf(x, b, c, loc, scale) result(y)
        !! Evaluate native truncpareto logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: b !! finite nonzero Pareto exponent
        real(dp), intent(in) :: c !! finite standardized upper endpoint greater than one
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, b, c, loc, scale)
    end function truncpareto_logpdf

    pure elemental function truncpareto_cdf(x, b, c, loc, scale) result(y)
        !! Evaluate native truncpareto cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: b !! finite nonzero Pareto exponent
        real(dp), intent(in) :: c !! finite standardized upper endpoint greater than one
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, b, c, loc, scale)
    end function truncpareto_cdf

    pure elemental function truncpareto_sf(x, b, c, loc, scale) result(y)
        !! Evaluate native truncpareto sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: b !! finite nonzero Pareto exponent
        real(dp), intent(in) :: c !! finite standardized upper endpoint greater than one
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, b, c, loc, scale)
    end function truncpareto_sf

    pure elemental function truncpareto_logcdf(x, b, c, loc, scale) result(y)
        !! Evaluate native truncpareto logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: b !! finite nonzero Pareto exponent
        real(dp), intent(in) :: c !! finite standardized upper endpoint greater than one
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, b, c, loc, scale)
    end function truncpareto_logcdf

    pure elemental function truncpareto_logsf(x, b, c, loc, scale) result(y)
        !! Evaluate native truncpareto logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: b !! finite nonzero Pareto exponent
        real(dp), intent(in) :: c !! finite standardized upper endpoint greater than one
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, b, c, loc, scale)
    end function truncpareto_logsf

    pure elemental function truncpareto_ppf(q, b, c, loc, scale) result(y)
        !! Evaluate native truncpareto ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: b !! finite nonzero Pareto exponent
        real(dp), intent(in) :: c !! finite standardized upper endpoint greater than one
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, b, c, loc, scale)
    end function truncpareto_ppf

    pure elemental function truncpareto_isf(q, b, c, loc, scale) result(y)
        !! Evaluate native truncpareto isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: b !! finite nonzero Pareto exponent
        real(dp), intent(in) :: c !! finite standardized upper endpoint greater than one
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, b, c, loc, scale)
    end function truncpareto_isf
end module scifort_truncpareto_probability_bridge
