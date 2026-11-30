! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_loglaplace_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_loglaplace, only : &
        native_pdf => loglaplace_pdf, &
        native_logpdf => loglaplace_logpdf, &
        native_cdf => loglaplace_cdf, &
        native_sf => loglaplace_sf, &
        native_logcdf => loglaplace_logcdf, &
        native_logsf => loglaplace_logsf, &
        native_ppf => loglaplace_ppf, &
        native_isf => loglaplace_isf
    implicit none
    private
    public :: loglaplace_pdf
    public :: loglaplace_logpdf
    public :: loglaplace_cdf
    public :: loglaplace_sf
    public :: loglaplace_logcdf
    public :: loglaplace_logsf
    public :: loglaplace_ppf
    public :: loglaplace_isf
contains

    pure elemental function loglaplace_pdf(x, c, loc, scale) result(y)
        !! Evaluate native loglaplace pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: c !! positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, c, loc, scale)
    end function loglaplace_pdf

    pure elemental function loglaplace_logpdf(x, c, loc, scale) result(y)
        !! Evaluate native loglaplace logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: c !! positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, c, loc, scale)
    end function loglaplace_logpdf

    pure elemental function loglaplace_cdf(x, c, loc, scale) result(y)
        !! Evaluate native loglaplace cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: c !! positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, c, loc, scale)
    end function loglaplace_cdf

    pure elemental function loglaplace_sf(x, c, loc, scale) result(y)
        !! Evaluate native loglaplace sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: c !! positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, c, loc, scale)
    end function loglaplace_sf

    pure elemental function loglaplace_logcdf(x, c, loc, scale) result(y)
        !! Evaluate native loglaplace logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: c !! positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, c, loc, scale)
    end function loglaplace_logcdf

    pure elemental function loglaplace_logsf(x, c, loc, scale) result(y)
        !! Evaluate native loglaplace logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: c !! positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, c, loc, scale)
    end function loglaplace_logsf

    pure elemental function loglaplace_ppf(q, c, loc, scale) result(y)
        !! Evaluate native loglaplace ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: c !! positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, c, loc, scale)
    end function loglaplace_ppf

    pure elemental function loglaplace_isf(q, c, loc, scale) result(y)
        !! Evaluate native loglaplace isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: c !! positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, c, loc, scale)
    end function loglaplace_isf
end module scifort_loglaplace_probability_bridge
