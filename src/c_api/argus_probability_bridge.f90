! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_argus_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_argus, only : &
        native_pdf => argus_pdf, &
        native_logpdf => argus_logpdf, &
        native_cdf => argus_cdf, &
        native_sf => argus_sf, &
        native_logcdf => argus_logcdf, &
        native_logsf => argus_logsf, &
        native_ppf => argus_ppf, &
        native_isf => argus_isf
    implicit none
    private
    public :: argus_pdf
    public :: argus_logpdf
    public :: argus_cdf
    public :: argus_sf
    public :: argus_logcdf
    public :: argus_logsf
    public :: argus_ppf
    public :: argus_isf
contains

    pure elemental function argus_pdf(x, chi, loc, scale) result(y)
        !! Evaluate native argus pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: chi !! positive finite ARGUS shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! support width, > 0
        real(dp) :: y

        y = native_pdf(x, chi, loc, scale)
    end function argus_pdf

    pure elemental function argus_logpdf(x, chi, loc, scale) result(y)
        !! Evaluate native argus logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: chi !! positive finite ARGUS shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! support width, > 0
        real(dp) :: y

        y = native_logpdf(x, chi, loc, scale)
    end function argus_logpdf

    pure elemental function argus_cdf(x, chi, loc, scale) result(y)
        !! Evaluate native argus cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: chi !! positive finite ARGUS shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! support width, > 0
        real(dp) :: y

        y = native_cdf(x, chi, loc, scale)
    end function argus_cdf

    pure elemental function argus_sf(x, chi, loc, scale) result(y)
        !! Evaluate native argus sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: chi !! positive finite ARGUS shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! support width, > 0
        real(dp) :: y

        y = native_sf(x, chi, loc, scale)
    end function argus_sf

    pure elemental function argus_logcdf(x, chi, loc, scale) result(y)
        !! Evaluate native argus logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: chi !! positive finite ARGUS shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! support width, > 0
        real(dp) :: y

        y = native_logcdf(x, chi, loc, scale)
    end function argus_logcdf

    pure elemental function argus_logsf(x, chi, loc, scale) result(y)
        !! Evaluate native argus logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: chi !! positive finite ARGUS shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! support width, > 0
        real(dp) :: y

        y = native_logsf(x, chi, loc, scale)
    end function argus_logsf

    pure elemental function argus_ppf(q, chi, loc, scale) result(y)
        !! Evaluate native argus ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: chi !! positive finite ARGUS shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! support width, > 0
        real(dp) :: y

        y = native_ppf(q, chi, loc, scale)
    end function argus_ppf

    pure elemental function argus_isf(q, chi, loc, scale) result(y)
        !! Evaluate native argus isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: chi !! positive finite ARGUS shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! support width, > 0
        real(dp) :: y

        y = native_isf(q, chi, loc, scale)
    end function argus_isf
end module scifort_argus_probability_bridge
