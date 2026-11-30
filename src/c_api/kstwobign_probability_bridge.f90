! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_kstwobign_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_kstwobign, only : &
        native_pdf => kstwobign_pdf, &
        native_logpdf => kstwobign_logpdf, &
        native_cdf => kstwobign_cdf, &
        native_sf => kstwobign_sf, &
        native_logcdf => kstwobign_logcdf, &
        native_logsf => kstwobign_logsf, &
        native_ppf => kstwobign_ppf, &
        native_isf => kstwobign_isf
    implicit none
    private
    public :: kstwobign_pdf
    public :: kstwobign_logpdf
    public :: kstwobign_cdf
    public :: kstwobign_sf
    public :: kstwobign_logcdf
    public :: kstwobign_logsf
    public :: kstwobign_ppf
    public :: kstwobign_isf
contains

    pure elemental function kstwobign_pdf(x, loc, scale) result(y)
        !! Evaluate native kstwobign pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_pdf(x, loc, scale)
    end function kstwobign_pdf

    pure elemental function kstwobign_logpdf(x, loc, scale) result(y)
        !! Evaluate native kstwobign logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logpdf(x, loc, scale)
    end function kstwobign_logpdf

    pure elemental function kstwobign_cdf(x, loc, scale) result(y)
        !! Evaluate native kstwobign cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_cdf(x, loc, scale)
    end function kstwobign_cdf

    pure elemental function kstwobign_sf(x, loc, scale) result(y)
        !! Evaluate native kstwobign sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_sf(x, loc, scale)
    end function kstwobign_sf

    pure elemental function kstwobign_logcdf(x, loc, scale) result(y)
        !! Evaluate native kstwobign logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logcdf(x, loc, scale)
    end function kstwobign_logcdf

    pure elemental function kstwobign_logsf(x, loc, scale) result(y)
        !! Evaluate native kstwobign logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logsf(x, loc, scale)
    end function kstwobign_logsf

    pure elemental function kstwobign_ppf(q, loc, scale) result(y)
        !! Evaluate native kstwobign ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_ppf(q, loc, scale)
    end function kstwobign_ppf

    pure elemental function kstwobign_isf(q, loc, scale) result(y)
        !! Evaluate native kstwobign isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_isf(q, loc, scale)
    end function kstwobign_isf
end module scifort_kstwobign_probability_bridge
