! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_invweibull_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_invweibull, only : &
        native_pdf => invweibull_pdf, &
        native_logpdf => invweibull_logpdf, &
        native_cdf => invweibull_cdf, &
        native_sf => invweibull_sf, &
        native_logcdf => invweibull_logcdf, &
        native_logsf => invweibull_logsf, &
        native_ppf => invweibull_ppf, &
        native_isf => invweibull_isf
    implicit none
    private
    public :: invweibull_pdf
    public :: invweibull_logpdf
    public :: invweibull_cdf
    public :: invweibull_sf
    public :: invweibull_logcdf
    public :: invweibull_logsf
    public :: invweibull_ppf
    public :: invweibull_isf
contains

    pure elemental function invweibull_pdf(x, c, loc, scale) result(y)
        !! Evaluate native invweibull pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: c !! positive finite inverse-Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, c, loc, scale)
    end function invweibull_pdf

    pure elemental function invweibull_logpdf(x, c, loc, scale) result(y)
        !! Evaluate native invweibull logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: c !! positive finite inverse-Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, c, loc, scale)
    end function invweibull_logpdf

    pure elemental function invweibull_cdf(x, c, loc, scale) result(y)
        !! Evaluate native invweibull cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability
        real(dp), intent(in) :: c !! positive finite inverse-Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, c, loc, scale)
    end function invweibull_cdf

    pure elemental function invweibull_sf(x, c, loc, scale) result(y)
        !! Evaluate native invweibull sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability
        real(dp), intent(in) :: c !! positive finite inverse-Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, c, loc, scale)
    end function invweibull_sf

    pure elemental function invweibull_logcdf(x, c, loc, scale) result(y)
        !! Evaluate native invweibull logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: c !! positive finite inverse-Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, c, loc, scale)
    end function invweibull_logcdf

    pure elemental function invweibull_logsf(x, c, loc, scale) result(y)
        !! Evaluate native invweibull logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: c !! positive finite inverse-Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, c, loc, scale)
    end function invweibull_logsf

    pure elemental function invweibull_ppf(q, c, loc, scale) result(y)
        !! Evaluate native invweibull ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: c !! positive finite inverse-Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, c, loc, scale)
    end function invweibull_ppf

    pure elemental function invweibull_isf(q, c, loc, scale) result(y)
        !! Evaluate native invweibull isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: c !! positive finite inverse-Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, c, loc, scale)
    end function invweibull_isf
end module scifort_invweibull_probability_bridge
