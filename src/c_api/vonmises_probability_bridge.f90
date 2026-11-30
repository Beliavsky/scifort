! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_vonmises_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_vonmises, only : &
        native_pdf => vonmises_pdf, &
        native_logpdf => vonmises_logpdf, &
        native_cdf => vonmises_cdf, &
        native_sf => vonmises_sf, &
        native_logcdf => vonmises_logcdf, &
        native_logsf => vonmises_logsf, &
        native_ppf => vonmises_ppf, &
        native_isf => vonmises_isf
    implicit none
    private
    public :: vonmises_pdf
    public :: vonmises_logpdf
    public :: vonmises_cdf
    public :: vonmises_sf
    public :: vonmises_logcdf
    public :: vonmises_logsf
    public :: vonmises_ppf
    public :: vonmises_isf
contains

    pure elemental function vonmises_pdf(x, kappa, loc, scale) result(y)
        !! Evaluate native vonmises pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! circular location parameter
        real(dp), intent(in) :: scale !! positive angular scale
        real(dp) :: y

        y = native_pdf(x, kappa, loc, scale)
    end function vonmises_pdf

    pure elemental function vonmises_logpdf(x, kappa, loc, scale) result(y)
        !! Evaluate native vonmises logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! circular location parameter
        real(dp), intent(in) :: scale !! positive angular scale
        real(dp) :: y

        y = native_logpdf(x, kappa, loc, scale)
    end function vonmises_logpdf

    pure elemental function vonmises_cdf(x, kappa, loc, scale) result(y)
        !! Evaluate native vonmises cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail circular CDF
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! circular location parameter
        real(dp), intent(in) :: scale !! positive angular scale
        real(dp) :: y

        y = native_cdf(x, kappa, loc, scale)
    end function vonmises_cdf

    pure elemental function vonmises_sf(x, kappa, loc, scale) result(y)
        !! Evaluate native vonmises sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of one minus the circular CDF
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! circular location parameter
        real(dp), intent(in) :: scale !! positive angular scale
        real(dp) :: y

        y = native_sf(x, kappa, loc, scale)
    end function vonmises_sf

    pure elemental function vonmises_logcdf(x, kappa, loc, scale) result(y)
        !! Evaluate native vonmises logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log of the circular CDF
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! circular location parameter
        real(dp), intent(in) :: scale !! positive angular scale
        real(dp) :: y

        y = native_logcdf(x, kappa, loc, scale)
    end function vonmises_logcdf

    pure elemental function vonmises_logsf(x, kappa, loc, scale) result(y)
        !! Evaluate native vonmises logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log of one minus the circular CDF
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! circular location parameter
        real(dp), intent(in) :: scale !! positive angular scale
        real(dp) :: y

        y = native_logsf(x, kappa, loc, scale)
    end function vonmises_logsf

    pure elemental function vonmises_ppf(q, kappa, loc, scale) result(y)
        !! Evaluate native vonmises ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! circular location parameter
        real(dp), intent(in) :: scale !! positive angular scale
        real(dp) :: y

        y = native_ppf(q, kappa, loc, scale)
    end function vonmises_ppf

    pure elemental function vonmises_isf(q, kappa, loc, scale) result(y)
        !! Evaluate native vonmises isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! circular location parameter
        real(dp), intent(in) :: scale !! positive angular scale
        real(dp) :: y

        y = native_isf(q, kappa, loc, scale)
    end function vonmises_isf
end module scifort_vonmises_probability_bridge
