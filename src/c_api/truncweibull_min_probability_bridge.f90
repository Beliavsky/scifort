! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_truncweibull_min_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_truncweibull_min, only : &
        native_pdf => truncweibull_min_pdf, &
        native_logpdf => truncweibull_min_logpdf, &
        native_cdf => truncweibull_min_cdf, &
        native_sf => truncweibull_min_sf, &
        native_logcdf => truncweibull_min_logcdf, &
        native_logsf => truncweibull_min_logsf, &
        native_ppf => truncweibull_min_ppf, &
        native_isf => truncweibull_min_isf
    implicit none
    private
    public :: truncweibull_min_pdf
    public :: truncweibull_min_logpdf
    public :: truncweibull_min_cdf
    public :: truncweibull_min_sf
    public :: truncweibull_min_logcdf
    public :: truncweibull_min_logsf
    public :: truncweibull_min_ppf
    public :: truncweibull_min_isf
contains

    pure elemental function truncweibull_min_pdf(x, c, a, b, loc, scale) result(y)
        !! Evaluate native truncweibull_min pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: c !! positive finite Weibull shape parameter
        real(dp), intent(in) :: a !! finite standardized lower truncation point, >= 0
        real(dp), intent(in) :: b !! finite standardized upper truncation point, > a
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, c, a, b, loc, scale)
    end function truncweibull_min_pdf

    pure elemental function truncweibull_min_logpdf(x, c, a, b, loc, scale) result(y)
        !! Evaluate native truncweibull_min logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: c !! positive finite Weibull shape parameter
        real(dp), intent(in) :: a !! finite standardized lower truncation point, >= 0
        real(dp), intent(in) :: b !! finite standardized upper truncation point, > a
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, c, a, b, loc, scale)
    end function truncweibull_min_logpdf

    pure elemental function truncweibull_min_cdf(x, c, a, b, loc, scale) result(y)
        !! Evaluate native truncweibull_min cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: c !! positive finite Weibull shape parameter
        real(dp), intent(in) :: a !! finite standardized lower truncation point, >= 0
        real(dp), intent(in) :: b !! finite standardized upper truncation point, > a
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, c, a, b, loc, scale)
    end function truncweibull_min_cdf

    pure elemental function truncweibull_min_sf(x, c, a, b, loc, scale) result(y)
        !! Evaluate native truncweibull_min sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: c !! positive finite Weibull shape parameter
        real(dp), intent(in) :: a !! finite standardized lower truncation point, >= 0
        real(dp), intent(in) :: b !! finite standardized upper truncation point, > a
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, c, a, b, loc, scale)
    end function truncweibull_min_sf

    pure elemental function truncweibull_min_logcdf(x, c, a, b, loc, scale) result(y)
        !! Evaluate native truncweibull_min logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: c !! positive finite Weibull shape parameter
        real(dp), intent(in) :: a !! finite standardized lower truncation point, >= 0
        real(dp), intent(in) :: b !! finite standardized upper truncation point, > a
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, c, a, b, loc, scale)
    end function truncweibull_min_logcdf

    pure elemental function truncweibull_min_logsf(x, c, a, b, loc, scale) result(y)
        !! Evaluate native truncweibull_min logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: c !! positive finite Weibull shape parameter
        real(dp), intent(in) :: a !! finite standardized lower truncation point, >= 0
        real(dp), intent(in) :: b !! finite standardized upper truncation point, > a
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, c, a, b, loc, scale)
    end function truncweibull_min_logsf

    pure elemental function truncweibull_min_ppf(q, c, a, b, loc, scale) result(y)
        !! Evaluate native truncweibull_min ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: c !! positive finite Weibull shape parameter
        real(dp), intent(in) :: a !! finite standardized lower truncation point, >= 0
        real(dp), intent(in) :: b !! finite standardized upper truncation point, > a
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, c, a, b, loc, scale)
    end function truncweibull_min_ppf

    pure elemental function truncweibull_min_isf(q, c, a, b, loc, scale) result(y)
        !! Evaluate native truncweibull_min isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: c !! positive finite Weibull shape parameter
        real(dp), intent(in) :: a !! finite standardized lower truncation point, >= 0
        real(dp), intent(in) :: b !! finite standardized upper truncation point, > a
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, c, a, b, loc, scale)
    end function truncweibull_min_isf
end module scifort_truncweibull_min_probability_bridge
