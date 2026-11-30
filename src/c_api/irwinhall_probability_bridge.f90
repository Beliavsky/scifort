! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_irwinhall_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_irwinhall, only : &
        native_pdf => irwinhall_pdf, &
        native_logpdf => irwinhall_logpdf, &
        native_cdf => irwinhall_cdf, &
        native_sf => irwinhall_sf, &
        native_logcdf => irwinhall_logcdf, &
        native_logsf => irwinhall_logsf, &
        native_ppf => irwinhall_ppf, &
        native_isf => irwinhall_isf
    implicit none
    private
    public :: irwinhall_pdf
    public :: irwinhall_logpdf
    public :: irwinhall_cdf
    public :: irwinhall_sf
    public :: irwinhall_logcdf
    public :: irwinhall_logsf
    public :: irwinhall_ppf
    public :: irwinhall_isf
contains

    pure elemental function irwinhall_pdf(x, n, loc, scale) result(y)
        !! Evaluate native irwinhall pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: n !! positive integer number of summed uniforms
        real(dp), intent(in) :: loc !! support location
        real(dp), intent(in) :: scale !! positive scale
        real(dp) :: y

        y = native_pdf(x, n, loc, scale)
    end function irwinhall_pdf

    pure elemental function irwinhall_logpdf(x, n, loc, scale) result(y)
        !! Evaluate native irwinhall logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: n !! positive integer number of summed uniforms
        real(dp), intent(in) :: loc !! support location
        real(dp), intent(in) :: scale !! positive scale
        real(dp) :: y

        y = native_logpdf(x, n, loc, scale)
    end function irwinhall_logpdf

    pure elemental function irwinhall_cdf(x, n, loc, scale) result(y)
        !! Evaluate native irwinhall cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of lower-tail probability P(X <= x)
        real(dp), intent(in) :: n !! positive integer number of summed uniforms
        real(dp), intent(in) :: loc !! support location
        real(dp), intent(in) :: scale !! positive scale
        real(dp) :: y

        y = native_cdf(x, n, loc, scale)
    end function irwinhall_cdf

    pure elemental function irwinhall_sf(x, n, loc, scale) result(y)
        !! Evaluate native irwinhall sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of upper-tail probability P(X > x)
        real(dp), intent(in) :: n !! positive integer number of summed uniforms
        real(dp), intent(in) :: loc !! support location
        real(dp), intent(in) :: scale !! positive scale
        real(dp) :: y

        y = native_sf(x, n, loc, scale)
    end function irwinhall_sf

    pure elemental function irwinhall_logcdf(x, n, loc, scale) result(y)
        !! Evaluate native irwinhall logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: n !! positive integer number of summed uniforms
        real(dp), intent(in) :: loc !! support location
        real(dp), intent(in) :: scale !! positive scale
        real(dp) :: y

        y = native_logcdf(x, n, loc, scale)
    end function irwinhall_logcdf

    pure elemental function irwinhall_logsf(x, n, loc, scale) result(y)
        !! Evaluate native irwinhall logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: n !! positive integer number of summed uniforms
        real(dp), intent(in) :: loc !! support location
        real(dp), intent(in) :: scale !! positive scale
        real(dp) :: y

        y = native_logsf(x, n, loc, scale)
    end function irwinhall_logsf

    pure elemental function irwinhall_ppf(q, n, loc, scale) result(y)
        !! Evaluate native irwinhall ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: n !! positive integer number of summed uniforms
        real(dp), intent(in) :: loc !! support location
        real(dp), intent(in) :: scale !! positive scale
        real(dp) :: y

        y = native_ppf(q, n, loc, scale)
    end function irwinhall_ppf

    pure elemental function irwinhall_isf(q, n, loc, scale) result(y)
        !! Evaluate native irwinhall isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: n !! positive integer number of summed uniforms
        real(dp), intent(in) :: loc !! support location
        real(dp), intent(in) :: scale !! positive scale
        real(dp) :: y

        y = native_isf(q, n, loc, scale)
    end function irwinhall_isf
end module scifort_irwinhall_probability_bridge
