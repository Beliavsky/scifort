! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_loguniform_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_loguniform, only : &
        native_pdf => loguniform_pdf, &
        native_logpdf => loguniform_logpdf, &
        native_cdf => loguniform_cdf, &
        native_sf => loguniform_sf, &
        native_logcdf => loguniform_logcdf, &
        native_logsf => loguniform_logsf, &
        native_ppf => loguniform_ppf, &
        native_isf => loguniform_isf
    implicit none
    private
    public :: loguniform_pdf
    public :: loguniform_logpdf
    public :: loguniform_cdf
    public :: loguniform_sf
    public :: loguniform_logcdf
    public :: loguniform_logsf
    public :: loguniform_ppf
    public :: loguniform_isf
contains

    pure elemental function loguniform_pdf(x, a, b, loc, scale) result(y)
        !! Evaluate native loguniform pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: a !! positive finite standardized lower endpoint
        real(dp), intent(in) :: b !! finite standardized upper endpoint greater than a
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, a, b, loc, scale)
    end function loguniform_pdf

    pure elemental function loguniform_logpdf(x, a, b, loc, scale) result(y)
        !! Evaluate native loguniform logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: a !! positive finite standardized lower endpoint
        real(dp), intent(in) :: b !! finite standardized upper endpoint greater than a
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, a, b, loc, scale)
    end function loguniform_logpdf

    pure elemental function loguniform_cdf(x, a, b, loc, scale) result(y)
        !! Evaluate native loguniform cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: a !! positive finite standardized lower endpoint
        real(dp), intent(in) :: b !! finite standardized upper endpoint greater than a
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, a, b, loc, scale)
    end function loguniform_cdf

    pure elemental function loguniform_sf(x, a, b, loc, scale) result(y)
        !! Evaluate native loguniform sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: a !! positive finite standardized lower endpoint
        real(dp), intent(in) :: b !! finite standardized upper endpoint greater than a
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, a, b, loc, scale)
    end function loguniform_sf

    pure elemental function loguniform_logcdf(x, a, b, loc, scale) result(y)
        !! Evaluate native loguniform logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: a !! positive finite standardized lower endpoint
        real(dp), intent(in) :: b !! finite standardized upper endpoint greater than a
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, a, b, loc, scale)
    end function loguniform_logcdf

    pure elemental function loguniform_logsf(x, a, b, loc, scale) result(y)
        !! Evaluate native loguniform logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: a !! positive finite standardized lower endpoint
        real(dp), intent(in) :: b !! finite standardized upper endpoint greater than a
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, a, b, loc, scale)
    end function loguniform_logsf

    pure elemental function loguniform_ppf(q, a, b, loc, scale) result(y)
        !! Evaluate native loguniform ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: a !! positive finite standardized lower endpoint
        real(dp), intent(in) :: b !! finite standardized upper endpoint greater than a
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, a, b, loc, scale)
    end function loguniform_ppf

    pure elemental function loguniform_isf(q, a, b, loc, scale) result(y)
        !! Evaluate native loguniform isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: a !! positive finite standardized lower endpoint
        real(dp), intent(in) :: b !! finite standardized upper endpoint greater than a
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, a, b, loc, scale)
    end function loguniform_isf
end module scifort_loguniform_probability_bridge
