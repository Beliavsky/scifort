! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_exponweib_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_exponweib, only : &
        native_pdf => exponweib_pdf, &
        native_logpdf => exponweib_logpdf, &
        native_cdf => exponweib_cdf, &
        native_sf => exponweib_sf, &
        native_logcdf => exponweib_logcdf, &
        native_logsf => exponweib_logsf, &
        native_ppf => exponweib_ppf, &
        native_isf => exponweib_isf
    implicit none
    private
    public :: exponweib_pdf
    public :: exponweib_logpdf
    public :: exponweib_cdf
    public :: exponweib_sf
    public :: exponweib_logcdf
    public :: exponweib_logsf
    public :: exponweib_ppf
    public :: exponweib_isf
contains

    pure elemental function exponweib_pdf(x, a, c, loc, scale) result(y)
        !! Evaluate native exponweib pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: a !! positive finite exponentiation shape parameter
        real(dp), intent(in) :: c !! positive finite Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, a, c, loc, scale)
    end function exponweib_pdf

    pure elemental function exponweib_logpdf(x, a, c, loc, scale) result(y)
        !! Evaluate native exponweib logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: a !! positive finite exponentiation shape parameter
        real(dp), intent(in) :: c !! positive finite Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, a, c, loc, scale)
    end function exponweib_logpdf

    pure elemental function exponweib_cdf(x, a, c, loc, scale) result(y)
        !! Evaluate native exponweib cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability
        real(dp), intent(in) :: a !! positive finite exponentiation shape parameter
        real(dp), intent(in) :: c !! positive finite Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, a, c, loc, scale)
    end function exponweib_cdf

    pure elemental function exponweib_sf(x, a, c, loc, scale) result(y)
        !! Evaluate native exponweib sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability
        real(dp), intent(in) :: a !! positive finite exponentiation shape parameter
        real(dp), intent(in) :: c !! positive finite Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, a, c, loc, scale)
    end function exponweib_sf

    pure elemental function exponweib_logcdf(x, a, c, loc, scale) result(y)
        !! Evaluate native exponweib logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: a !! positive finite exponentiation shape parameter
        real(dp), intent(in) :: c !! positive finite Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, a, c, loc, scale)
    end function exponweib_logcdf

    pure elemental function exponweib_logsf(x, a, c, loc, scale) result(y)
        !! Evaluate native exponweib logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: a !! positive finite exponentiation shape parameter
        real(dp), intent(in) :: c !! positive finite Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, a, c, loc, scale)
    end function exponweib_logsf

    pure elemental function exponweib_ppf(q, a, c, loc, scale) result(y)
        !! Evaluate native exponweib ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: a !! positive finite exponentiation shape parameter
        real(dp), intent(in) :: c !! positive finite Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, a, c, loc, scale)
    end function exponweib_ppf

    pure elemental function exponweib_isf(q, a, c, loc, scale) result(y)
        !! Evaluate native exponweib isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: a !! positive finite exponentiation shape parameter
        real(dp), intent(in) :: c !! positive finite Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, a, c, loc, scale)
    end function exponweib_isf
end module scifort_exponweib_probability_bridge
