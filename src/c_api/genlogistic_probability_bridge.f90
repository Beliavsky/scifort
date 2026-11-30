! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_genlogistic_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_genlogistic, only : &
        native_pdf => genlogistic_pdf, &
        native_logpdf => genlogistic_logpdf, &
        native_cdf => genlogistic_cdf, &
        native_sf => genlogistic_sf, &
        native_logcdf => genlogistic_logcdf, &
        native_logsf => genlogistic_logsf, &
        native_ppf => genlogistic_ppf, &
        native_isf => genlogistic_isf
    implicit none
    private
    public :: genlogistic_pdf
    public :: genlogistic_logpdf
    public :: genlogistic_cdf
    public :: genlogistic_sf
    public :: genlogistic_logcdf
    public :: genlogistic_logsf
    public :: genlogistic_ppf
    public :: genlogistic_isf
contains

    pure elemental function genlogistic_pdf(x, c, loc, scale) result(y)
        !! Evaluate native genlogistic pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, c, loc, scale)
    end function genlogistic_pdf

    pure elemental function genlogistic_logpdf(x, c, loc, scale) result(y)
        !! Evaluate native genlogistic logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, c, loc, scale)
    end function genlogistic_logpdf

    pure elemental function genlogistic_cdf(x, c, loc, scale) result(y)
        !! Evaluate native genlogistic cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, c, loc, scale)
    end function genlogistic_cdf

    pure elemental function genlogistic_sf(x, c, loc, scale) result(y)
        !! Evaluate native genlogistic sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, c, loc, scale)
    end function genlogistic_sf

    pure elemental function genlogistic_logcdf(x, c, loc, scale) result(y)
        !! Evaluate native genlogistic logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, c, loc, scale)
    end function genlogistic_logcdf

    pure elemental function genlogistic_logsf(x, c, loc, scale) result(y)
        !! Evaluate native genlogistic logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, c, loc, scale)
    end function genlogistic_logsf

    pure elemental function genlogistic_ppf(q, c, loc, scale) result(y)
        !! Evaluate native genlogistic ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, c, loc, scale)
    end function genlogistic_ppf

    pure elemental function genlogistic_isf(q, c, loc, scale) result(y)
        !! Evaluate native genlogistic isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, c, loc, scale)
    end function genlogistic_isf
end module scifort_genlogistic_probability_bridge
