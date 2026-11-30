! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_hypsecant_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_hypsecant, only : &
        native_pdf => hypsecant_pdf, &
        native_logpdf => hypsecant_logpdf, &
        native_cdf => hypsecant_cdf, &
        native_sf => hypsecant_sf, &
        native_logcdf => hypsecant_logcdf, &
        native_logsf => hypsecant_logsf, &
        native_ppf => hypsecant_ppf, &
        native_isf => hypsecant_isf
    implicit none
    private
    public :: hypsecant_pdf
    public :: hypsecant_logpdf
    public :: hypsecant_cdf
    public :: hypsecant_sf
    public :: hypsecant_logcdf
    public :: hypsecant_logsf
    public :: hypsecant_ppf
    public :: hypsecant_isf
contains

    pure elemental function hypsecant_pdf(x, loc, scale) result(y)
        !! Evaluate native hypsecant pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_pdf(x, loc, scale)
    end function hypsecant_pdf

    pure elemental function hypsecant_logpdf(x, loc, scale) result(y)
        !! Evaluate native hypsecant logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logpdf(x, loc, scale)
    end function hypsecant_logpdf

    pure elemental function hypsecant_cdf(x, loc, scale) result(y)
        !! Evaluate native hypsecant cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_cdf(x, loc, scale)
    end function hypsecant_cdf

    pure elemental function hypsecant_sf(x, loc, scale) result(y)
        !! Evaluate native hypsecant sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_sf(x, loc, scale)
    end function hypsecant_sf

    pure elemental function hypsecant_logcdf(x, loc, scale) result(y)
        !! Evaluate native hypsecant logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logcdf(x, loc, scale)
    end function hypsecant_logcdf

    pure elemental function hypsecant_logsf(x, loc, scale) result(y)
        !! Evaluate native hypsecant logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logsf(x, loc, scale)
    end function hypsecant_logsf

    pure elemental function hypsecant_ppf(q, loc, scale) result(y)
        !! Evaluate native hypsecant ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_ppf(q, loc, scale)
    end function hypsecant_ppf

    pure elemental function hypsecant_isf(q, loc, scale) result(y)
        !! Evaluate native hypsecant isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_isf(q, loc, scale)
    end function hypsecant_isf
end module scifort_hypsecant_probability_bridge
