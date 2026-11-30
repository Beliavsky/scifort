! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_powernorm_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_powernorm, only : &
        native_pdf => powernorm_pdf, &
        native_logpdf => powernorm_logpdf, &
        native_cdf => powernorm_cdf, &
        native_sf => powernorm_sf, &
        native_logcdf => powernorm_logcdf, &
        native_logsf => powernorm_logsf, &
        native_ppf => powernorm_ppf, &
        native_isf => powernorm_isf
    implicit none
    private
    public :: powernorm_pdf
    public :: powernorm_logpdf
    public :: powernorm_cdf
    public :: powernorm_sf
    public :: powernorm_logcdf
    public :: powernorm_logsf
    public :: powernorm_ppf
    public :: powernorm_isf
contains

    pure elemental function powernorm_pdf(x, c, loc, scale) result(y)
        !! Evaluate native powernorm pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: c !! positive power-normal shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, c, loc, scale)
    end function powernorm_pdf

    pure elemental function powernorm_logpdf(x, c, loc, scale) result(y)
        !! Evaluate native powernorm logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: c !! positive power-normal shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, c, loc, scale)
    end function powernorm_logpdf

    pure elemental function powernorm_cdf(x, c, loc, scale) result(y)
        !! Evaluate native powernorm cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of P(X <= x)
        real(dp), intent(in) :: c !! positive power-normal shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, c, loc, scale)
    end function powernorm_cdf

    pure elemental function powernorm_sf(x, c, loc, scale) result(y)
        !! Evaluate native powernorm sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of P(X > x)
        real(dp), intent(in) :: c !! positive power-normal shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, c, loc, scale)
    end function powernorm_sf

    pure elemental function powernorm_logcdf(x, c, loc, scale) result(y)
        !! Evaluate native powernorm logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: c !! positive power-normal shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, c, loc, scale)
    end function powernorm_logcdf

    pure elemental function powernorm_logsf(x, c, loc, scale) result(y)
        !! Evaluate native powernorm logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: c !! positive power-normal shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, c, loc, scale)
    end function powernorm_logsf

    pure elemental function powernorm_ppf(q, c, loc, scale) result(y)
        !! Evaluate native powernorm ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: c !! positive power-normal shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, c, loc, scale)
    end function powernorm_ppf

    pure elemental function powernorm_isf(q, c, loc, scale) result(y)
        !! Evaluate native powernorm isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: c !! positive power-normal shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, c, loc, scale)
    end function powernorm_isf
end module scifort_powernorm_probability_bridge
