! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_gennorm_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_gennorm, only : &
        native_pdf => gennorm_pdf, &
        native_logpdf => gennorm_logpdf, &
        native_cdf => gennorm_cdf, &
        native_sf => gennorm_sf, &
        native_logcdf => gennorm_logcdf, &
        native_logsf => gennorm_logsf, &
        native_ppf => gennorm_ppf, &
        native_isf => gennorm_isf
    implicit none
    private
    public :: gennorm_pdf
    public :: gennorm_logpdf
    public :: gennorm_cdf
    public :: gennorm_sf
    public :: gennorm_logcdf
    public :: gennorm_logsf
    public :: gennorm_ppf
    public :: gennorm_isf
contains

    pure elemental function gennorm_pdf(x, beta, loc, scale) result(y)
        !! Evaluate native gennorm pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: beta !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, beta, loc, scale)
    end function gennorm_pdf

    pure elemental function gennorm_logpdf(x, beta, loc, scale) result(y)
        !! Evaluate native gennorm logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: beta !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, beta, loc, scale)
    end function gennorm_logpdf

    pure elemental function gennorm_cdf(x, beta, loc, scale) result(y)
        !! Evaluate native gennorm cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: beta !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, beta, loc, scale)
    end function gennorm_cdf

    pure elemental function gennorm_sf(x, beta, loc, scale) result(y)
        !! Evaluate native gennorm sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: beta !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, beta, loc, scale)
    end function gennorm_sf

    pure elemental function gennorm_logcdf(x, beta, loc, scale) result(y)
        !! Evaluate native gennorm logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: beta !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, beta, loc, scale)
    end function gennorm_logcdf

    pure elemental function gennorm_logsf(x, beta, loc, scale) result(y)
        !! Evaluate native gennorm logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: beta !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, beta, loc, scale)
    end function gennorm_logsf

    pure elemental function gennorm_ppf(q, beta, loc, scale) result(y)
        !! Evaluate native gennorm ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: beta !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, beta, loc, scale)
    end function gennorm_ppf

    pure elemental function gennorm_isf(q, beta, loc, scale) result(y)
        !! Evaluate native gennorm isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: beta !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, beta, loc, scale)
    end function gennorm_isf
end module scifort_gennorm_probability_bridge
