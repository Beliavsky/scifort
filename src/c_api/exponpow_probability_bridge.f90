! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_exponpow_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_exponpow, only : &
        native_pdf => exponpow_pdf, &
        native_logpdf => exponpow_logpdf, &
        native_cdf => exponpow_cdf, &
        native_sf => exponpow_sf, &
        native_logcdf => exponpow_logcdf, &
        native_logsf => exponpow_logsf, &
        native_ppf => exponpow_ppf, &
        native_isf => exponpow_isf
    implicit none
    private
    public :: exponpow_pdf
    public :: exponpow_logpdf
    public :: exponpow_cdf
    public :: exponpow_sf
    public :: exponpow_logcdf
    public :: exponpow_logsf
    public :: exponpow_ppf
    public :: exponpow_isf
contains

    pure elemental function exponpow_pdf(x, b, loc, scale) result(y)
        !! Evaluate native exponpow pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: b !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, b, loc, scale)
    end function exponpow_pdf

    pure elemental function exponpow_logpdf(x, b, loc, scale) result(y)
        !! Evaluate native exponpow logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: b !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, b, loc, scale)
    end function exponpow_logpdf

    pure elemental function exponpow_cdf(x, b, loc, scale) result(y)
        !! Evaluate native exponpow cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability
        real(dp), intent(in) :: b !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, b, loc, scale)
    end function exponpow_cdf

    pure elemental function exponpow_sf(x, b, loc, scale) result(y)
        !! Evaluate native exponpow sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability
        real(dp), intent(in) :: b !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, b, loc, scale)
    end function exponpow_sf

    pure elemental function exponpow_logcdf(x, b, loc, scale) result(y)
        !! Evaluate native exponpow logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: b !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, b, loc, scale)
    end function exponpow_logcdf

    pure elemental function exponpow_logsf(x, b, loc, scale) result(y)
        !! Evaluate native exponpow logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: b !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, b, loc, scale)
    end function exponpow_logsf

    pure elemental function exponpow_ppf(q, b, loc, scale) result(y)
        !! Evaluate native exponpow ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: b !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, b, loc, scale)
    end function exponpow_ppf

    pure elemental function exponpow_isf(q, b, loc, scale) result(y)
        !! Evaluate native exponpow isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: b !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, b, loc, scale)
    end function exponpow_isf
end module scifort_exponpow_probability_bridge
