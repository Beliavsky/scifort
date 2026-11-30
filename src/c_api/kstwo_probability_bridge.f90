! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_kstwo_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_kstwo, only : &
        native_pdf => kstwo_pdf, &
        native_logpdf => kstwo_logpdf, &
        native_cdf => kstwo_cdf, &
        native_sf => kstwo_sf, &
        native_logcdf => kstwo_logcdf, &
        native_logsf => kstwo_logsf, &
        native_ppf => kstwo_ppf, &
        native_isf => kstwo_isf
    implicit none
    private
    public :: kstwo_pdf
    public :: kstwo_logpdf
    public :: kstwo_cdf
    public :: kstwo_sf
    public :: kstwo_logcdf
    public :: kstwo_logsf
    public :: kstwo_ppf
    public :: kstwo_isf
contains

    pure elemental function kstwo_pdf(x, n, loc, scale) result(y)
        !! Evaluate native kstwo pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: n !! positive integer sample size
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! positive support scale
        real(dp) :: y

        y = native_pdf(x, n, loc, scale)
    end function kstwo_pdf

    pure elemental function kstwo_logpdf(x, n, loc, scale) result(y)
        !! Evaluate native kstwo logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: n !! positive integer sample size
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! positive support scale
        real(dp) :: y

        y = native_logpdf(x, n, loc, scale)
    end function kstwo_logpdf

    pure elemental function kstwo_cdf(x, n, loc, scale) result(y)
        !! Evaluate native kstwo cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of lower-tail probability P(X <= x)
        real(dp), intent(in) :: n !! positive integer sample size
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! positive support scale
        real(dp) :: y

        y = native_cdf(x, n, loc, scale)
    end function kstwo_cdf

    pure elemental function kstwo_sf(x, n, loc, scale) result(y)
        !! Evaluate native kstwo sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of upper-tail probability P(X > x)
        real(dp), intent(in) :: n !! positive integer sample size
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! positive support scale
        real(dp) :: y

        y = native_sf(x, n, loc, scale)
    end function kstwo_sf

    pure elemental function kstwo_logcdf(x, n, loc, scale) result(y)
        !! Evaluate native kstwo logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: n !! positive integer sample size
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! positive support scale
        real(dp) :: y

        y = native_logcdf(x, n, loc, scale)
    end function kstwo_logcdf

    pure elemental function kstwo_logsf(x, n, loc, scale) result(y)
        !! Evaluate native kstwo logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: n !! positive integer sample size
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! positive support scale
        real(dp) :: y

        y = native_logsf(x, n, loc, scale)
    end function kstwo_logsf

    pure elemental function kstwo_ppf(q, n, loc, scale) result(y)
        !! Evaluate native kstwo ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: n !! positive integer sample size
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! positive support scale
        real(dp) :: y

        y = native_ppf(q, n, loc, scale)
    end function kstwo_ppf

    pure elemental function kstwo_isf(q, n, loc, scale) result(y)
        !! Evaluate native kstwo isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: n !! positive integer sample size
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! positive support scale
        real(dp) :: y

        y = native_isf(q, n, loc, scale)
    end function kstwo_isf
end module scifort_kstwo_probability_bridge
