! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_gompertz_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_gompertz, only : &
        native_pdf => gompertz_pdf, &
        native_logpdf => gompertz_logpdf, &
        native_cdf => gompertz_cdf, &
        native_sf => gompertz_sf, &
        native_logcdf => gompertz_logcdf, &
        native_logsf => gompertz_logsf, &
        native_ppf => gompertz_ppf, &
        native_isf => gompertz_isf
    implicit none
    private
    public :: gompertz_pdf
    public :: gompertz_logpdf
    public :: gompertz_cdf
    public :: gompertz_sf
    public :: gompertz_logcdf
    public :: gompertz_logsf
    public :: gompertz_ppf
    public :: gompertz_isf
contains

    pure elemental function gompertz_pdf(x, c, loc, scale) result(y)
        !! Evaluate native gompertz pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: c !! positive finite Gompertz shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, c, loc, scale)
    end function gompertz_pdf

    pure elemental function gompertz_logpdf(x, c, loc, scale) result(y)
        !! Evaluate native gompertz logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: c !! positive finite Gompertz shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, c, loc, scale)
    end function gompertz_logpdf

    pure elemental function gompertz_cdf(x, c, loc, scale) result(y)
        !! Evaluate native gompertz cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability
        real(dp), intent(in) :: c !! positive finite Gompertz shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, c, loc, scale)
    end function gompertz_cdf

    pure elemental function gompertz_sf(x, c, loc, scale) result(y)
        !! Evaluate native gompertz sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability
        real(dp), intent(in) :: c !! positive finite Gompertz shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, c, loc, scale)
    end function gompertz_sf

    pure elemental function gompertz_logcdf(x, c, loc, scale) result(y)
        !! Evaluate native gompertz logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: c !! positive finite Gompertz shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, c, loc, scale)
    end function gompertz_logcdf

    pure elemental function gompertz_logsf(x, c, loc, scale) result(y)
        !! Evaluate native gompertz logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: c !! positive finite Gompertz shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, c, loc, scale)
    end function gompertz_logsf

    pure elemental function gompertz_ppf(q, c, loc, scale) result(y)
        !! Evaluate native gompertz ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: c !! positive finite Gompertz shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, c, loc, scale)
    end function gompertz_ppf

    pure elemental function gompertz_isf(q, c, loc, scale) result(y)
        !! Evaluate native gompertz isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: c !! positive finite Gompertz shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, c, loc, scale)
    end function gompertz_isf
end module scifort_gompertz_probability_bridge
