! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_betaprime_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_betaprime, only : &
        native_pdf => betaprime_pdf, &
        native_logpdf => betaprime_logpdf, &
        native_cdf => betaprime_cdf, &
        native_sf => betaprime_sf, &
        native_logcdf => betaprime_logcdf, &
        native_logsf => betaprime_logsf, &
        native_ppf => betaprime_ppf, &
        native_isf => betaprime_isf
    implicit none
    private
    public :: betaprime_pdf
    public :: betaprime_logpdf
    public :: betaprime_cdf
    public :: betaprime_sf
    public :: betaprime_logcdf
    public :: betaprime_logsf
    public :: betaprime_ppf
    public :: betaprime_isf
contains

    pure elemental function betaprime_pdf(x, a, b, loc, scale) result(y)
        !! Evaluate native betaprime pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: a !! positive finite first shape parameter
        real(dp), intent(in) :: b !! positive finite second shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, a, b, loc, scale)
    end function betaprime_pdf

    pure elemental function betaprime_logpdf(x, a, b, loc, scale) result(y)
        !! Evaluate native betaprime logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: a !! positive finite first shape parameter
        real(dp), intent(in) :: b !! positive finite second shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, a, b, loc, scale)
    end function betaprime_logpdf

    pure elemental function betaprime_cdf(x, a, b, loc, scale) result(y)
        !! Evaluate native betaprime cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability
        real(dp), intent(in) :: a !! positive finite first shape parameter
        real(dp), intent(in) :: b !! positive finite second shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, a, b, loc, scale)
    end function betaprime_cdf

    pure elemental function betaprime_sf(x, a, b, loc, scale) result(y)
        !! Evaluate native betaprime sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability
        real(dp), intent(in) :: a !! positive finite first shape parameter
        real(dp), intent(in) :: b !! positive finite second shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, a, b, loc, scale)
    end function betaprime_sf

    pure elemental function betaprime_logcdf(x, a, b, loc, scale) result(y)
        !! Evaluate native betaprime logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: a !! positive finite first shape parameter
        real(dp), intent(in) :: b !! positive finite second shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, a, b, loc, scale)
    end function betaprime_logcdf

    pure elemental function betaprime_logsf(x, a, b, loc, scale) result(y)
        !! Evaluate native betaprime logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: a !! positive finite first shape parameter
        real(dp), intent(in) :: b !! positive finite second shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, a, b, loc, scale)
    end function betaprime_logsf

    pure elemental function betaprime_ppf(q, a, b, loc, scale) result(y)
        !! Evaluate native betaprime ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: a !! positive finite first shape parameter
        real(dp), intent(in) :: b !! positive finite second shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, a, b, loc, scale)
    end function betaprime_ppf

    pure elemental function betaprime_isf(q, a, b, loc, scale) result(y)
        !! Evaluate native betaprime isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: a !! positive finite first shape parameter
        real(dp), intent(in) :: b !! positive finite second shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, a, b, loc, scale)
    end function betaprime_isf
end module scifort_betaprime_probability_bridge
