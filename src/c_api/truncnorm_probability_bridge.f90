! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_truncnorm_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_truncnorm, only : &
        native_pdf => truncnorm_pdf, &
        native_logpdf => truncnorm_logpdf, &
        native_cdf => truncnorm_cdf, &
        native_sf => truncnorm_sf, &
        native_logcdf => truncnorm_logcdf, &
        native_logsf => truncnorm_logsf, &
        native_ppf => truncnorm_ppf, &
        native_isf => truncnorm_isf
    implicit none
    private
    public :: truncnorm_pdf
    public :: truncnorm_logpdf
    public :: truncnorm_cdf
    public :: truncnorm_sf
    public :: truncnorm_logcdf
    public :: truncnorm_logsf
    public :: truncnorm_ppf
    public :: truncnorm_isf
contains

    pure elemental function truncnorm_pdf(x, a, b, loc, scale) result(y)
        !! Evaluate native truncnorm pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: a !! finite standardized lower truncation point
        real(dp), intent(in) :: b !! finite standardized upper truncation point greater than a
        real(dp), intent(in) :: loc !! parent-normal location
        real(dp), intent(in) :: scale !! parent-normal standard deviation
        real(dp) :: y

        y = native_pdf(x, a, b, loc, scale)
    end function truncnorm_pdf

    pure elemental function truncnorm_logpdf(x, a, b, loc, scale) result(y)
        !! Evaluate native truncnorm logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: a !! finite standardized lower truncation point
        real(dp), intent(in) :: b !! finite standardized upper truncation point greater than a
        real(dp), intent(in) :: loc !! parent-normal location
        real(dp), intent(in) :: scale !! parent-normal standard deviation
        real(dp) :: y

        y = native_logpdf(x, a, b, loc, scale)
    end function truncnorm_logpdf

    pure elemental function truncnorm_cdf(x, a, b, loc, scale) result(y)
        !! Evaluate native truncnorm cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: a !! finite standardized lower truncation point
        real(dp), intent(in) :: b !! finite standardized upper truncation point greater than a
        real(dp), intent(in) :: loc !! parent-normal location
        real(dp), intent(in) :: scale !! parent-normal standard deviation
        real(dp) :: y

        y = native_cdf(x, a, b, loc, scale)
    end function truncnorm_cdf

    pure elemental function truncnorm_sf(x, a, b, loc, scale) result(y)
        !! Evaluate native truncnorm sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: a !! finite standardized lower truncation point
        real(dp), intent(in) :: b !! finite standardized upper truncation point greater than a
        real(dp), intent(in) :: loc !! parent-normal location
        real(dp), intent(in) :: scale !! parent-normal standard deviation
        real(dp) :: y

        y = native_sf(x, a, b, loc, scale)
    end function truncnorm_sf

    pure elemental function truncnorm_logcdf(x, a, b, loc, scale) result(y)
        !! Evaluate native truncnorm logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: a !! finite standardized lower truncation point
        real(dp), intent(in) :: b !! finite standardized upper truncation point greater than a
        real(dp), intent(in) :: loc !! parent-normal location
        real(dp), intent(in) :: scale !! parent-normal standard deviation
        real(dp) :: y

        y = native_logcdf(x, a, b, loc, scale)
    end function truncnorm_logcdf

    pure elemental function truncnorm_logsf(x, a, b, loc, scale) result(y)
        !! Evaluate native truncnorm logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: a !! finite standardized lower truncation point
        real(dp), intent(in) :: b !! finite standardized upper truncation point greater than a
        real(dp), intent(in) :: loc !! parent-normal location
        real(dp), intent(in) :: scale !! parent-normal standard deviation
        real(dp) :: y

        y = native_logsf(x, a, b, loc, scale)
    end function truncnorm_logsf

    pure elemental function truncnorm_ppf(q, a, b, loc, scale) result(y)
        !! Evaluate native truncnorm ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: a !! finite standardized lower truncation point
        real(dp), intent(in) :: b !! finite standardized upper truncation point greater than a
        real(dp), intent(in) :: loc !! parent-normal location
        real(dp), intent(in) :: scale !! parent-normal standard deviation
        real(dp) :: y

        y = native_ppf(q, a, b, loc, scale)
    end function truncnorm_ppf

    pure elemental function truncnorm_isf(q, a, b, loc, scale) result(y)
        !! Evaluate native truncnorm isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: a !! finite standardized lower truncation point
        real(dp), intent(in) :: b !! finite standardized upper truncation point greater than a
        real(dp), intent(in) :: loc !! parent-normal location
        real(dp), intent(in) :: scale !! parent-normal standard deviation
        real(dp) :: y

        y = native_isf(q, a, b, loc, scale)
    end function truncnorm_isf
end module scifort_truncnorm_probability_bridge
