! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_maxwell_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_maxwell, only : &
        native_pdf => maxwell_pdf, &
        native_logpdf => maxwell_logpdf, &
        native_cdf => maxwell_cdf, &
        native_sf => maxwell_sf, &
        native_logcdf => maxwell_logcdf, &
        native_logsf => maxwell_logsf, &
        native_ppf => maxwell_ppf, &
        native_isf => maxwell_isf
    implicit none
    private
    public :: maxwell_pdf
    public :: maxwell_logpdf
    public :: maxwell_cdf
    public :: maxwell_sf
    public :: maxwell_logcdf
    public :: maxwell_logsf
    public :: maxwell_ppf
    public :: maxwell_isf
contains

    pure elemental function maxwell_pdf(x, loc, scale) result(y)
        !! Evaluate native maxwell pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_pdf(x, loc, scale)
    end function maxwell_pdf

    pure elemental function maxwell_logpdf(x, loc, scale) result(y)
        !! Evaluate native maxwell logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logpdf(x, loc, scale)
    end function maxwell_logpdf

    pure elemental function maxwell_cdf(x, loc, scale) result(y)
        !! Evaluate native maxwell cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_cdf(x, loc, scale)
    end function maxwell_cdf

    pure elemental function maxwell_sf(x, loc, scale) result(y)
        !! Evaluate native maxwell sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_sf(x, loc, scale)
    end function maxwell_sf

    pure elemental function maxwell_logcdf(x, loc, scale) result(y)
        !! Evaluate native maxwell logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logcdf(x, loc, scale)
    end function maxwell_logcdf

    pure elemental function maxwell_logsf(x, loc, scale) result(y)
        !! Evaluate native maxwell logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logsf(x, loc, scale)
    end function maxwell_logsf

    pure elemental function maxwell_ppf(q, loc, scale) result(y)
        !! Evaluate native maxwell ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_ppf(q, loc, scale)
    end function maxwell_ppf

    pure elemental function maxwell_isf(q, loc, scale) result(y)
        !! Evaluate native maxwell isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_isf(q, loc, scale)
    end function maxwell_isf
end module scifort_maxwell_probability_bridge
