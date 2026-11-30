! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_halfnorm_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_halfnorm, only : &
        native_pdf => halfnorm_pdf, &
        native_logpdf => halfnorm_logpdf, &
        native_cdf => halfnorm_cdf, &
        native_sf => halfnorm_sf, &
        native_logcdf => halfnorm_logcdf, &
        native_logsf => halfnorm_logsf, &
        native_ppf => halfnorm_ppf, &
        native_isf => halfnorm_isf
    implicit none
    private
    public :: halfnorm_pdf
    public :: halfnorm_logpdf
    public :: halfnorm_cdf
    public :: halfnorm_sf
    public :: halfnorm_logcdf
    public :: halfnorm_logsf
    public :: halfnorm_ppf
    public :: halfnorm_isf
contains

    pure elemental function halfnorm_pdf(x, loc, scale) result(y)
        !! Evaluate native halfnorm pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_pdf(x, loc, scale)
    end function halfnorm_pdf

    pure elemental function halfnorm_logpdf(x, loc, scale) result(y)
        !! Evaluate native halfnorm logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logpdf(x, loc, scale)
    end function halfnorm_logpdf

    pure elemental function halfnorm_cdf(x, loc, scale) result(y)
        !! Evaluate native halfnorm cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_cdf(x, loc, scale)
    end function halfnorm_cdf

    pure elemental function halfnorm_sf(x, loc, scale) result(y)
        !! Evaluate native halfnorm sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_sf(x, loc, scale)
    end function halfnorm_sf

    pure elemental function halfnorm_logcdf(x, loc, scale) result(y)
        !! Evaluate native halfnorm logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logcdf(x, loc, scale)
    end function halfnorm_logcdf

    pure elemental function halfnorm_logsf(x, loc, scale) result(y)
        !! Evaluate native halfnorm logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logsf(x, loc, scale)
    end function halfnorm_logsf

    pure elemental function halfnorm_ppf(q, loc, scale) result(y)
        !! Evaluate native halfnorm ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_ppf(q, loc, scale)
    end function halfnorm_ppf

    pure elemental function halfnorm_isf(q, loc, scale) result(y)
        !! Evaluate native halfnorm isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_isf(q, loc, scale)
    end function halfnorm_isf
end module scifort_halfnorm_probability_bridge
