! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_skewnorm_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_skewnorm, only : &
        native_pdf => skewnorm_pdf, &
        native_logpdf => skewnorm_logpdf, &
        native_cdf => skewnorm_cdf, &
        native_sf => skewnorm_sf, &
        native_logcdf => skewnorm_logcdf, &
        native_logsf => skewnorm_logsf, &
        native_ppf => skewnorm_ppf, &
        native_isf => skewnorm_isf
    implicit none
    private
    public :: skewnorm_pdf
    public :: skewnorm_logpdf
    public :: skewnorm_cdf
    public :: skewnorm_sf
    public :: skewnorm_logcdf
    public :: skewnorm_logsf
    public :: skewnorm_ppf
    public :: skewnorm_isf
contains

    pure elemental function skewnorm_pdf(x, a, loc, scale) result(y)
        !! Evaluate native skewnorm pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: a !! finite skewness shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, a, loc, scale)
    end function skewnorm_pdf

    pure elemental function skewnorm_logpdf(x, a, loc, scale) result(y)
        !! Evaluate native skewnorm logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: a !! finite skewness shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, a, loc, scale)
    end function skewnorm_logpdf

    pure elemental function skewnorm_cdf(x, a, loc, scale) result(y)
        !! Evaluate native skewnorm cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of lower-tail probability P(X <= x)
        real(dp), intent(in) :: a !! finite skewness shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, a, loc, scale)
    end function skewnorm_cdf

    pure elemental function skewnorm_sf(x, a, loc, scale) result(y)
        !! Evaluate native skewnorm sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of upper-tail probability P(X > x)
        real(dp), intent(in) :: a !! finite skewness shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, a, loc, scale)
    end function skewnorm_sf

    pure elemental function skewnorm_logcdf(x, a, loc, scale) result(y)
        !! Evaluate native skewnorm logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: a !! finite skewness shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, a, loc, scale)
    end function skewnorm_logcdf

    pure elemental function skewnorm_logsf(x, a, loc, scale) result(y)
        !! Evaluate native skewnorm logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: a !! finite skewness shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, a, loc, scale)
    end function skewnorm_logsf

    pure elemental function skewnorm_ppf(q, a, loc, scale) result(y)
        !! Evaluate native skewnorm ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: a !! finite skewness shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, a, loc, scale)
    end function skewnorm_ppf

    pure elemental function skewnorm_isf(q, a, loc, scale) result(y)
        !! Evaluate native skewnorm isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: a !! finite skewness shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, a, loc, scale)
    end function skewnorm_isf
end module scifort_skewnorm_probability_bridge
