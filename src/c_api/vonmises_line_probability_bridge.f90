! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_vonmises_line_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_vonmises_line, only : &
        native_pdf => vonmises_line_pdf, &
        native_logpdf => vonmises_line_logpdf, &
        native_cdf => vonmises_line_cdf, &
        native_sf => vonmises_line_sf, &
        native_logcdf => vonmises_line_logcdf, &
        native_logsf => vonmises_line_logsf, &
        native_ppf => vonmises_line_ppf, &
        native_isf => vonmises_line_isf
    implicit none
    private
    public :: vonmises_line_pdf
    public :: vonmises_line_logpdf
    public :: vonmises_line_cdf
    public :: vonmises_line_sf
    public :: vonmises_line_logcdf
    public :: vonmises_line_logsf
    public :: vonmises_line_ppf
    public :: vonmises_line_isf
contains

    pure elemental function vonmises_line_pdf(x, kappa, loc, scale) result(y)
        !! Evaluate native vonmises_line pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! center of the finite support
        real(dp), intent(in) :: scale !! positive angular scale
        real(dp) :: y

        y = native_pdf(x, kappa, loc, scale)
    end function vonmises_line_pdf

    pure elemental function vonmises_line_logpdf(x, kappa, loc, scale) result(y)
        !! Evaluate native vonmises_line logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! center of the finite support
        real(dp), intent(in) :: scale !! positive angular scale
        real(dp) :: y

        y = native_logpdf(x, kappa, loc, scale)
    end function vonmises_line_logpdf

    pure elemental function vonmises_line_cdf(x, kappa, loc, scale) result(y)
        !! Evaluate native vonmises_line cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! center of the finite support
        real(dp), intent(in) :: scale !! positive angular scale
        real(dp) :: y

        y = native_cdf(x, kappa, loc, scale)
    end function vonmises_line_cdf

    pure elemental function vonmises_line_sf(x, kappa, loc, scale) result(y)
        !! Evaluate native vonmises_line sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! center of the finite support
        real(dp), intent(in) :: scale !! positive angular scale
        real(dp) :: y

        y = native_sf(x, kappa, loc, scale)
    end function vonmises_line_sf

    pure elemental function vonmises_line_logcdf(x, kappa, loc, scale) result(y)
        !! Evaluate native vonmises_line logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! center of the finite support
        real(dp), intent(in) :: scale !! positive angular scale
        real(dp) :: y

        y = native_logcdf(x, kappa, loc, scale)
    end function vonmises_line_logcdf

    pure elemental function vonmises_line_logsf(x, kappa, loc, scale) result(y)
        !! Evaluate native vonmises_line logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! center of the finite support
        real(dp), intent(in) :: scale !! positive angular scale
        real(dp) :: y

        y = native_logsf(x, kappa, loc, scale)
    end function vonmises_line_logsf

    pure elemental function vonmises_line_ppf(q, kappa, loc, scale) result(y)
        !! Evaluate native vonmises_line ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! center of the finite support
        real(dp), intent(in) :: scale !! positive angular scale
        real(dp) :: y

        y = native_ppf(q, kappa, loc, scale)
    end function vonmises_line_ppf

    pure elemental function vonmises_line_isf(q, kappa, loc, scale) result(y)
        !! Evaluate native vonmises_line isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! center of the finite support
        real(dp), intent(in) :: scale !! positive angular scale
        real(dp) :: y

        y = native_isf(q, kappa, loc, scale)
    end function vonmises_line_isf
end module scifort_vonmises_line_probability_bridge
