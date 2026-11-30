! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_genextreme_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_genextreme, only : &
        native_pdf => genextreme_pdf, &
        native_logpdf => genextreme_logpdf, &
        native_cdf => genextreme_cdf, &
        native_sf => genextreme_sf, &
        native_logcdf => genextreme_logcdf, &
        native_logsf => genextreme_logsf, &
        native_ppf => genextreme_ppf, &
        native_isf => genextreme_isf
    implicit none
    private
    public :: genextreme_pdf
    public :: genextreme_logpdf
    public :: genextreme_cdf
    public :: genextreme_sf
    public :: genextreme_logcdf
    public :: genextreme_logsf
    public :: genextreme_ppf
    public :: genextreme_isf
contains

    pure elemental function genextreme_pdf(x, c, loc, scale) result(y)
        !! Evaluate native genextreme pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: c !! finite generalized-extreme-value shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, c, loc, scale)
    end function genextreme_pdf

    pure elemental function genextreme_logpdf(x, c, loc, scale) result(y)
        !! Evaluate native genextreme logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: c !! finite generalized-extreme-value shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, c, loc, scale)
    end function genextreme_logpdf

    pure elemental function genextreme_cdf(x, c, loc, scale) result(y)
        !! Evaluate native genextreme cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: c !! finite generalized-extreme-value shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, c, loc, scale)
    end function genextreme_cdf

    pure elemental function genextreme_sf(x, c, loc, scale) result(y)
        !! Evaluate native genextreme sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: c !! finite generalized-extreme-value shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, c, loc, scale)
    end function genextreme_sf

    pure elemental function genextreme_logcdf(x, c, loc, scale) result(y)
        !! Evaluate native genextreme logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: c !! finite generalized-extreme-value shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, c, loc, scale)
    end function genextreme_logcdf

    pure elemental function genextreme_logsf(x, c, loc, scale) result(y)
        !! Evaluate native genextreme logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: c !! finite generalized-extreme-value shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, c, loc, scale)
    end function genextreme_logsf

    pure elemental function genextreme_ppf(q, c, loc, scale) result(y)
        !! Evaluate native genextreme ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: c !! finite generalized-extreme-value shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, c, loc, scale)
    end function genextreme_ppf

    pure elemental function genextreme_isf(q, c, loc, scale) result(y)
        !! Evaluate native genextreme isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: c !! finite generalized-extreme-value shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, c, loc, scale)
    end function genextreme_isf
end module scifort_genextreme_probability_bridge
