! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_arcsine_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_arcsine, only : &
        native_pdf => arcsine_pdf, &
        native_logpdf => arcsine_logpdf, &
        native_cdf => arcsine_cdf, &
        native_sf => arcsine_sf, &
        native_logcdf => arcsine_logcdf, &
        native_logsf => arcsine_logsf, &
        native_ppf => arcsine_ppf, &
        native_isf => arcsine_isf
    implicit none
    private
    public :: arcsine_pdf
    public :: arcsine_logpdf
    public :: arcsine_cdf
    public :: arcsine_sf
    public :: arcsine_logcdf
    public :: arcsine_logsf
    public :: arcsine_ppf
    public :: arcsine_isf
contains

    pure elemental function arcsine_pdf(x, loc, scale) result(y)
        !! Evaluate native arcsine pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! support width, finite and > 0; required at this boundary
        real(dp) :: y

        y = native_pdf(x, loc, scale)
    end function arcsine_pdf

    pure elemental function arcsine_logpdf(x, loc, scale) result(y)
        !! Evaluate native arcsine logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! support width, finite and > 0; required at this boundary
        real(dp) :: y

        y = native_logpdf(x, loc, scale)
    end function arcsine_logpdf

    pure elemental function arcsine_cdf(x, loc, scale) result(y)
        !! Evaluate native arcsine cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! support width, finite and > 0; required at this boundary
        real(dp) :: y

        y = native_cdf(x, loc, scale)
    end function arcsine_cdf

    pure elemental function arcsine_sf(x, loc, scale) result(y)
        !! Evaluate native arcsine sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! support width, finite and > 0; required at this boundary
        real(dp) :: y

        y = native_sf(x, loc, scale)
    end function arcsine_sf

    pure elemental function arcsine_logcdf(x, loc, scale) result(y)
        !! Evaluate native arcsine logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! support width, finite and > 0; required at this boundary
        real(dp) :: y

        y = native_logcdf(x, loc, scale)
    end function arcsine_logcdf

    pure elemental function arcsine_logsf(x, loc, scale) result(y)
        !! Evaluate native arcsine logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! support width, finite and > 0; required at this boundary
        real(dp) :: y

        y = native_logsf(x, loc, scale)
    end function arcsine_logsf

    pure elemental function arcsine_ppf(q, loc, scale) result(y)
        !! Evaluate native arcsine ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! support width, finite and > 0; required at this boundary
        real(dp) :: y

        y = native_ppf(q, loc, scale)
    end function arcsine_ppf

    pure elemental function arcsine_isf(q, loc, scale) result(y)
        !! Evaluate native arcsine isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! support width, finite and > 0; required at this boundary
        real(dp) :: y

        y = native_isf(q, loc, scale)
    end function arcsine_isf
end module scifort_arcsine_probability_bridge
