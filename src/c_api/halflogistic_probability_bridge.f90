! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_halflogistic_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_halflogistic, only : &
        native_pdf => halflogistic_pdf, &
        native_logpdf => halflogistic_logpdf, &
        native_cdf => halflogistic_cdf, &
        native_sf => halflogistic_sf, &
        native_logcdf => halflogistic_logcdf, &
        native_logsf => halflogistic_logsf, &
        native_ppf => halflogistic_ppf, &
        native_isf => halflogistic_isf
    implicit none
    private
    public :: halflogistic_pdf
    public :: halflogistic_logpdf
    public :: halflogistic_cdf
    public :: halflogistic_sf
    public :: halflogistic_logcdf
    public :: halflogistic_logsf
    public :: halflogistic_ppf
    public :: halflogistic_isf
contains

    pure elemental function halflogistic_pdf(x, loc, scale) result(y)
        !! Evaluate native halflogistic pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_pdf(x, loc, scale)
    end function halflogistic_pdf

    pure elemental function halflogistic_logpdf(x, loc, scale) result(y)
        !! Evaluate native halflogistic logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logpdf(x, loc, scale)
    end function halflogistic_logpdf

    pure elemental function halflogistic_cdf(x, loc, scale) result(y)
        !! Evaluate native halflogistic cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_cdf(x, loc, scale)
    end function halflogistic_cdf

    pure elemental function halflogistic_sf(x, loc, scale) result(y)
        !! Evaluate native halflogistic sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_sf(x, loc, scale)
    end function halflogistic_sf

    pure elemental function halflogistic_logcdf(x, loc, scale) result(y)
        !! Evaluate native halflogistic logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logcdf(x, loc, scale)
    end function halflogistic_logcdf

    pure elemental function halflogistic_logsf(x, loc, scale) result(y)
        !! Evaluate native halflogistic logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logsf(x, loc, scale)
    end function halflogistic_logsf

    pure elemental function halflogistic_ppf(q, loc, scale) result(y)
        !! Evaluate native halflogistic ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_ppf(q, loc, scale)
    end function halflogistic_ppf

    pure elemental function halflogistic_isf(q, loc, scale) result(y)
        !! Evaluate native halflogistic isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_isf(q, loc, scale)
    end function halflogistic_isf
end module scifort_halflogistic_probability_bridge
