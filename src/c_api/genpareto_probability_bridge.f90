! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_genpareto_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_genpareto, only : &
        native_pdf => genpareto_pdf, &
        native_logpdf => genpareto_logpdf, &
        native_cdf => genpareto_cdf, &
        native_sf => genpareto_sf, &
        native_logcdf => genpareto_logcdf, &
        native_logsf => genpareto_logsf, &
        native_ppf => genpareto_ppf, &
        native_isf => genpareto_isf
    implicit none
    private
    public :: genpareto_pdf
    public :: genpareto_logpdf
    public :: genpareto_cdf
    public :: genpareto_sf
    public :: genpareto_logcdf
    public :: genpareto_logsf
    public :: genpareto_ppf
    public :: genpareto_isf
contains

    pure elemental function genpareto_pdf(x, c, loc, scale) result(y)
        !! Evaluate native genpareto pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: c !! finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, c, loc, scale)
    end function genpareto_pdf

    pure elemental function genpareto_logpdf(x, c, loc, scale) result(y)
        !! Evaluate native genpareto logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: c !! finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, c, loc, scale)
    end function genpareto_logpdf

    pure elemental function genpareto_cdf(x, c, loc, scale) result(y)
        !! Evaluate native genpareto cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: c !! finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, c, loc, scale)
    end function genpareto_cdf

    pure elemental function genpareto_sf(x, c, loc, scale) result(y)
        !! Evaluate native genpareto sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: c !! finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, c, loc, scale)
    end function genpareto_sf

    pure elemental function genpareto_logcdf(x, c, loc, scale) result(y)
        !! Evaluate native genpareto logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: c !! finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, c, loc, scale)
    end function genpareto_logcdf

    pure elemental function genpareto_logsf(x, c, loc, scale) result(y)
        !! Evaluate native genpareto logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: c !! finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, c, loc, scale)
    end function genpareto_logsf

    pure elemental function genpareto_ppf(q, c, loc, scale) result(y)
        !! Evaluate native genpareto ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: c !! finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, c, loc, scale)
    end function genpareto_ppf

    pure elemental function genpareto_isf(q, c, loc, scale) result(y)
        !! Evaluate native genpareto isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: c !! finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, c, loc, scale)
    end function genpareto_isf
end module scifort_genpareto_probability_bridge
