! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_fatiguelife_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_fatiguelife, only : &
        native_pdf => fatiguelife_pdf, &
        native_logpdf => fatiguelife_logpdf, &
        native_cdf => fatiguelife_cdf, &
        native_sf => fatiguelife_sf, &
        native_logcdf => fatiguelife_logcdf, &
        native_logsf => fatiguelife_logsf, &
        native_ppf => fatiguelife_ppf, &
        native_isf => fatiguelife_isf
    implicit none
    private
    public :: fatiguelife_pdf
    public :: fatiguelife_logpdf
    public :: fatiguelife_cdf
    public :: fatiguelife_sf
    public :: fatiguelife_logcdf
    public :: fatiguelife_logsf
    public :: fatiguelife_ppf
    public :: fatiguelife_isf
contains

    pure elemental function fatiguelife_pdf(x, c, loc, scale) result(y)
        !! Evaluate native fatiguelife pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, c, loc, scale)
    end function fatiguelife_pdf

    pure elemental function fatiguelife_logpdf(x, c, loc, scale) result(y)
        !! Evaluate native fatiguelife logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, c, loc, scale)
    end function fatiguelife_logpdf

    pure elemental function fatiguelife_cdf(x, c, loc, scale) result(y)
        !! Evaluate native fatiguelife cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, c, loc, scale)
    end function fatiguelife_cdf

    pure elemental function fatiguelife_sf(x, c, loc, scale) result(y)
        !! Evaluate native fatiguelife sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, c, loc, scale)
    end function fatiguelife_sf

    pure elemental function fatiguelife_logcdf(x, c, loc, scale) result(y)
        !! Evaluate native fatiguelife logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, c, loc, scale)
    end function fatiguelife_logcdf

    pure elemental function fatiguelife_logsf(x, c, loc, scale) result(y)
        !! Evaluate native fatiguelife logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, c, loc, scale)
    end function fatiguelife_logsf

    pure elemental function fatiguelife_ppf(q, c, loc, scale) result(y)
        !! Evaluate native fatiguelife ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, c, loc, scale)
    end function fatiguelife_ppf

    pure elemental function fatiguelife_isf(q, c, loc, scale) result(y)
        !! Evaluate native fatiguelife isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, c, loc, scale)
    end function fatiguelife_isf
end module scifort_fatiguelife_probability_bridge
