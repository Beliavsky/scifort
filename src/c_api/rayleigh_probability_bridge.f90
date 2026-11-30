! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_rayleigh_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_rayleigh, only : &
        native_pdf => rayleigh_pdf, &
        native_logpdf => rayleigh_logpdf, &
        native_cdf => rayleigh_cdf, &
        native_sf => rayleigh_sf, &
        native_logcdf => rayleigh_logcdf, &
        native_logsf => rayleigh_logsf, &
        native_ppf => rayleigh_ppf, &
        native_isf => rayleigh_isf
    implicit none
    private
    public :: rayleigh_pdf
    public :: rayleigh_logpdf
    public :: rayleigh_cdf
    public :: rayleigh_sf
    public :: rayleigh_logcdf
    public :: rayleigh_logsf
    public :: rayleigh_ppf
    public :: rayleigh_isf
contains

    pure elemental function rayleigh_pdf(x, loc, scale) result(y)
        !! Evaluate native rayleigh pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: loc !! lower end of the support; required at this boundary
        real(dp), intent(in) :: scale !! scale parameter, finite and > 0; required at this boundary
        real(dp) :: y

        y = native_pdf(x, loc, scale)
    end function rayleigh_pdf

    pure elemental function rayleigh_logpdf(x, loc, scale) result(y)
        !! Evaluate native rayleigh logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: loc !! lower end of the support; required at this boundary
        real(dp), intent(in) :: scale !! scale parameter, finite and > 0; required at this boundary
        real(dp) :: y

        y = native_logpdf(x, loc, scale)
    end function rayleigh_logpdf

    pure elemental function rayleigh_cdf(x, loc, scale) result(y)
        !! Evaluate native rayleigh cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: loc !! lower end of the support; required at this boundary
        real(dp), intent(in) :: scale !! scale parameter, finite and > 0; required at this boundary
        real(dp) :: y

        y = native_cdf(x, loc, scale)
    end function rayleigh_cdf

    pure elemental function rayleigh_sf(x, loc, scale) result(y)
        !! Evaluate native rayleigh sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: loc !! lower end of the support; required at this boundary
        real(dp), intent(in) :: scale !! scale parameter, finite and > 0; required at this boundary
        real(dp) :: y

        y = native_sf(x, loc, scale)
    end function rayleigh_sf

    pure elemental function rayleigh_logcdf(x, loc, scale) result(y)
        !! Evaluate native rayleigh logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: loc !! lower end of the support; required at this boundary
        real(dp), intent(in) :: scale !! scale parameter, finite and > 0; required at this boundary
        real(dp) :: y

        y = native_logcdf(x, loc, scale)
    end function rayleigh_logcdf

    pure elemental function rayleigh_logsf(x, loc, scale) result(y)
        !! Evaluate native rayleigh logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: loc !! lower end of the support; required at this boundary
        real(dp), intent(in) :: scale !! scale parameter, finite and > 0; required at this boundary
        real(dp) :: y

        y = native_logsf(x, loc, scale)
    end function rayleigh_logsf

    pure elemental function rayleigh_ppf(q, loc, scale) result(y)
        !! Evaluate native rayleigh ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! lower end of the support; required at this boundary
        real(dp), intent(in) :: scale !! scale parameter, finite and > 0; required at this boundary
        real(dp) :: y

        y = native_ppf(q, loc, scale)
    end function rayleigh_ppf

    pure elemental function rayleigh_isf(q, loc, scale) result(y)
        !! Evaluate native rayleigh isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! lower end of the support; required at this boundary
        real(dp), intent(in) :: scale !! scale parameter, finite and > 0; required at this boundary
        real(dp) :: y

        y = native_isf(q, loc, scale)
    end function rayleigh_isf
end module scifort_rayleigh_probability_bridge
