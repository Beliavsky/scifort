! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_semicircular_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_semicircular, only : &
        native_pdf => semicircular_pdf, &
        native_logpdf => semicircular_logpdf, &
        native_cdf => semicircular_cdf, &
        native_sf => semicircular_sf, &
        native_logcdf => semicircular_logcdf, &
        native_logsf => semicircular_logsf, &
        native_ppf => semicircular_ppf, &
        native_isf => semicircular_isf
    implicit none
    private
    public :: semicircular_pdf
    public :: semicircular_logpdf
    public :: semicircular_cdf
    public :: semicircular_sf
    public :: semicircular_logcdf
    public :: semicircular_logsf
    public :: semicircular_ppf
    public :: semicircular_isf
contains

    pure elemental function semicircular_pdf(x, loc, scale) result(y)
        !! Evaluate native semicircular pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_pdf(x, loc, scale)
    end function semicircular_pdf

    pure elemental function semicircular_logpdf(x, loc, scale) result(y)
        !! Evaluate native semicircular logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logpdf(x, loc, scale)
    end function semicircular_logpdf

    pure elemental function semicircular_cdf(x, loc, scale) result(y)
        !! Evaluate native semicircular cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_cdf(x, loc, scale)
    end function semicircular_cdf

    pure elemental function semicircular_sf(x, loc, scale) result(y)
        !! Evaluate native semicircular sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_sf(x, loc, scale)
    end function semicircular_sf

    pure elemental function semicircular_logcdf(x, loc, scale) result(y)
        !! Evaluate native semicircular logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logcdf(x, loc, scale)
    end function semicircular_logcdf

    pure elemental function semicircular_logsf(x, loc, scale) result(y)
        !! Evaluate native semicircular logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logsf(x, loc, scale)
    end function semicircular_logsf

    pure elemental function semicircular_ppf(q, loc, scale) result(y)
        !! Evaluate native semicircular ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_ppf(q, loc, scale)
    end function semicircular_ppf

    pure elemental function semicircular_isf(q, loc, scale) result(y)
        !! Evaluate native semicircular isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_isf(q, loc, scale)
    end function semicircular_isf
end module scifort_semicircular_probability_bridge
