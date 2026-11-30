! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_genhalflogistic_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_genhalflogistic, only : &
        native_pdf => genhalflogistic_pdf, &
        native_logpdf => genhalflogistic_logpdf, &
        native_cdf => genhalflogistic_cdf, &
        native_sf => genhalflogistic_sf, &
        native_logcdf => genhalflogistic_logcdf, &
        native_logsf => genhalflogistic_logsf, &
        native_ppf => genhalflogistic_ppf, &
        native_isf => genhalflogistic_isf
    implicit none
    private
    public :: genhalflogistic_pdf
    public :: genhalflogistic_logpdf
    public :: genhalflogistic_cdf
    public :: genhalflogistic_sf
    public :: genhalflogistic_logcdf
    public :: genhalflogistic_logsf
    public :: genhalflogistic_ppf
    public :: genhalflogistic_isf
contains

    pure elemental function genhalflogistic_pdf(x, c, loc, scale) result(y)
        !! Evaluate native genhalflogistic pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, c, loc, scale)
    end function genhalflogistic_pdf

    pure elemental function genhalflogistic_logpdf(x, c, loc, scale) result(y)
        !! Evaluate native genhalflogistic logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, c, loc, scale)
    end function genhalflogistic_logpdf

    pure elemental function genhalflogistic_cdf(x, c, loc, scale) result(y)
        !! Evaluate native genhalflogistic cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, c, loc, scale)
    end function genhalflogistic_cdf

    pure elemental function genhalflogistic_sf(x, c, loc, scale) result(y)
        !! Evaluate native genhalflogistic sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, c, loc, scale)
    end function genhalflogistic_sf

    pure elemental function genhalflogistic_logcdf(x, c, loc, scale) result(y)
        !! Evaluate native genhalflogistic logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, c, loc, scale)
    end function genhalflogistic_logcdf

    pure elemental function genhalflogistic_logsf(x, c, loc, scale) result(y)
        !! Evaluate native genhalflogistic logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, c, loc, scale)
    end function genhalflogistic_logsf

    pure elemental function genhalflogistic_ppf(q, c, loc, scale) result(y)
        !! Evaluate native genhalflogistic ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, c, loc, scale)
    end function genhalflogistic_ppf

    pure elemental function genhalflogistic_isf(q, c, loc, scale) result(y)
        !! Evaluate native genhalflogistic isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, c, loc, scale)
    end function genhalflogistic_isf
end module scifort_genhalflogistic_probability_bridge
