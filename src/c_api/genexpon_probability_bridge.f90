! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_genexpon_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_genexpon, only : &
        native_pdf => genexpon_pdf, &
        native_logpdf => genexpon_logpdf, &
        native_cdf => genexpon_cdf, &
        native_sf => genexpon_sf, &
        native_logcdf => genexpon_logcdf, &
        native_logsf => genexpon_logsf, &
        native_ppf => genexpon_ppf, &
        native_isf => genexpon_isf
    implicit none
    private
    public :: genexpon_pdf
    public :: genexpon_logpdf
    public :: genexpon_cdf
    public :: genexpon_sf
    public :: genexpon_logcdf
    public :: genexpon_logsf
    public :: genexpon_ppf
    public :: genexpon_isf
contains

    pure elemental function genexpon_pdf(x, a, b, c, loc, scale) result(y)
        !! Evaluate native genexpon pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: a !! positive first rate parameter
        real(dp), intent(in) :: b !! positive second rate parameter
        real(dp), intent(in) :: c !! positive exponential-decay parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, a, b, c, loc, scale)
    end function genexpon_pdf

    pure elemental function genexpon_logpdf(x, a, b, c, loc, scale) result(y)
        !! Evaluate native genexpon logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: a !! positive first rate parameter
        real(dp), intent(in) :: b !! positive second rate parameter
        real(dp), intent(in) :: c !! positive exponential-decay parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, a, b, c, loc, scale)
    end function genexpon_logpdf

    pure elemental function genexpon_cdf(x, a, b, c, loc, scale) result(y)
        !! Evaluate native genexpon cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of lower-tail probability P(X <= x)
        real(dp), intent(in) :: a !! positive first rate parameter
        real(dp), intent(in) :: b !! positive second rate parameter
        real(dp), intent(in) :: c !! positive exponential-decay parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, a, b, c, loc, scale)
    end function genexpon_cdf

    pure elemental function genexpon_sf(x, a, b, c, loc, scale) result(y)
        !! Evaluate native genexpon sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of upper-tail probability P(X > x)
        real(dp), intent(in) :: a !! positive first rate parameter
        real(dp), intent(in) :: b !! positive second rate parameter
        real(dp), intent(in) :: c !! positive exponential-decay parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, a, b, c, loc, scale)
    end function genexpon_sf

    pure elemental function genexpon_logcdf(x, a, b, c, loc, scale) result(y)
        !! Evaluate native genexpon logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: a !! positive first rate parameter
        real(dp), intent(in) :: b !! positive second rate parameter
        real(dp), intent(in) :: c !! positive exponential-decay parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, a, b, c, loc, scale)
    end function genexpon_logcdf

    pure elemental function genexpon_logsf(x, a, b, c, loc, scale) result(y)
        !! Evaluate native genexpon logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: a !! positive first rate parameter
        real(dp), intent(in) :: b !! positive second rate parameter
        real(dp), intent(in) :: c !! positive exponential-decay parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, a, b, c, loc, scale)
    end function genexpon_logsf

    pure elemental function genexpon_ppf(q, a, b, c, loc, scale) result(y)
        !! Evaluate native genexpon ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: a !! positive first rate parameter
        real(dp), intent(in) :: b !! positive second rate parameter
        real(dp), intent(in) :: c !! positive exponential-decay parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, a, b, c, loc, scale)
    end function genexpon_ppf

    pure elemental function genexpon_isf(q, a, b, c, loc, scale) result(y)
        !! Evaluate native genexpon isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: a !! positive first rate parameter
        real(dp), intent(in) :: b !! positive second rate parameter
        real(dp), intent(in) :: c !! positive exponential-decay parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, a, b, c, loc, scale)
    end function genexpon_isf
end module scifort_genexpon_probability_bridge
