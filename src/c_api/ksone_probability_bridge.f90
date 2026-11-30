! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_ksone_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_ksone, only : &
        native_pdf => ksone_pdf, &
        native_logpdf => ksone_logpdf, &
        native_cdf => ksone_cdf, &
        native_sf => ksone_sf, &
        native_logcdf => ksone_logcdf, &
        native_logsf => ksone_logsf, &
        native_ppf => ksone_ppf, &
        native_isf => ksone_isf
    implicit none
    private
    public :: ksone_pdf
    public :: ksone_logpdf
    public :: ksone_cdf
    public :: ksone_sf
    public :: ksone_logcdf
    public :: ksone_logsf
    public :: ksone_ppf
    public :: ksone_isf
contains

    pure elemental function ksone_pdf(x, n, loc, scale) result(y)
        !! Evaluate native ksone pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: n !! positive integer sample size
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! positive support scale
        real(dp) :: y

        y = native_pdf(x, n, loc, scale)
    end function ksone_pdf

    pure elemental function ksone_logpdf(x, n, loc, scale) result(y)
        !! Evaluate native ksone logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: n !! positive integer sample size
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! positive support scale
        real(dp) :: y

        y = native_logpdf(x, n, loc, scale)
    end function ksone_logpdf

    pure elemental function ksone_cdf(x, n, loc, scale) result(y)
        !! Evaluate native ksone cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of lower-tail probability P(X <= x)
        real(dp), intent(in) :: n !! positive integer sample size
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! positive support scale
        real(dp) :: y

        y = native_cdf(x, n, loc, scale)
    end function ksone_cdf

    pure elemental function ksone_sf(x, n, loc, scale) result(y)
        !! Evaluate native ksone sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of upper-tail probability P(X > x)
        real(dp), intent(in) :: n !! positive integer sample size
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! positive support scale
        real(dp) :: y

        y = native_sf(x, n, loc, scale)
    end function ksone_sf

    pure elemental function ksone_logcdf(x, n, loc, scale) result(y)
        !! Evaluate native ksone logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: n !! positive integer sample size
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! positive support scale
        real(dp) :: y

        y = native_logcdf(x, n, loc, scale)
    end function ksone_logcdf

    pure elemental function ksone_logsf(x, n, loc, scale) result(y)
        !! Evaluate native ksone logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: n !! positive integer sample size
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! positive support scale
        real(dp) :: y

        y = native_logsf(x, n, loc, scale)
    end function ksone_logsf

    pure elemental function ksone_ppf(q, n, loc, scale) result(y)
        !! Evaluate native ksone ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: n !! positive integer sample size
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! positive support scale
        real(dp) :: y

        y = native_ppf(q, n, loc, scale)
    end function ksone_ppf

    pure elemental function ksone_isf(q, n, loc, scale) result(y)
        !! Evaluate native ksone isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: n !! positive integer sample size
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! positive support scale
        real(dp) :: y

        y = native_isf(q, n, loc, scale)
    end function ksone_isf
end module scifort_ksone_probability_bridge
