! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_halfgennorm_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_halfgennorm, only : &
        native_pdf => halfgennorm_pdf, &
        native_logpdf => halfgennorm_logpdf, &
        native_cdf => halfgennorm_cdf, &
        native_sf => halfgennorm_sf, &
        native_logcdf => halfgennorm_logcdf, &
        native_logsf => halfgennorm_logsf, &
        native_ppf => halfgennorm_ppf, &
        native_isf => halfgennorm_isf
    implicit none
    private
    public :: halfgennorm_pdf
    public :: halfgennorm_logpdf
    public :: halfgennorm_cdf
    public :: halfgennorm_sf
    public :: halfgennorm_logcdf
    public :: halfgennorm_logsf
    public :: halfgennorm_ppf
    public :: halfgennorm_isf
contains

    pure elemental function halfgennorm_pdf(x, beta, loc, scale) result(y)
        !! Evaluate native halfgennorm pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: beta !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, beta, loc, scale)
    end function halfgennorm_pdf

    pure elemental function halfgennorm_logpdf(x, beta, loc, scale) result(y)
        !! Evaluate native halfgennorm logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: beta !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, beta, loc, scale)
    end function halfgennorm_logpdf

    pure elemental function halfgennorm_cdf(x, beta, loc, scale) result(y)
        !! Evaluate native halfgennorm cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: beta !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, beta, loc, scale)
    end function halfgennorm_cdf

    pure elemental function halfgennorm_sf(x, beta, loc, scale) result(y)
        !! Evaluate native halfgennorm sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: beta !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, beta, loc, scale)
    end function halfgennorm_sf

    pure elemental function halfgennorm_logcdf(x, beta, loc, scale) result(y)
        !! Evaluate native halfgennorm logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: beta !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, beta, loc, scale)
    end function halfgennorm_logcdf

    pure elemental function halfgennorm_logsf(x, beta, loc, scale) result(y)
        !! Evaluate native halfgennorm logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: beta !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, beta, loc, scale)
    end function halfgennorm_logsf

    pure elemental function halfgennorm_ppf(q, beta, loc, scale) result(y)
        !! Evaluate native halfgennorm ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: beta !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, beta, loc, scale)
    end function halfgennorm_ppf

    pure elemental function halfgennorm_isf(q, beta, loc, scale) result(y)
        !! Evaluate native halfgennorm isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: beta !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, beta, loc, scale)
    end function halfgennorm_isf
end module scifort_halfgennorm_probability_bridge
