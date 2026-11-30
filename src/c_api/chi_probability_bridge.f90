! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_chi_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_chi, only : &
        native_pdf => chi_pdf, &
        native_logpdf => chi_logpdf, &
        native_cdf => chi_cdf, &
        native_sf => chi_sf, &
        native_logcdf => chi_logcdf, &
        native_logsf => chi_logsf, &
        native_ppf => chi_ppf, &
        native_isf => chi_isf
    implicit none
    private
    public :: chi_pdf
    public :: chi_logpdf
    public :: chi_cdf
    public :: chi_sf
    public :: chi_logcdf
    public :: chi_logsf
    public :: chi_ppf
    public :: chi_isf
contains

    pure elemental function chi_pdf(x, df, loc, scale) result(y)
        !! Evaluate native chi pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: df !! degrees of freedom, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, df, loc, scale)
    end function chi_pdf

    pure elemental function chi_logpdf(x, df, loc, scale) result(y)
        !! Evaluate native chi logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: df !! degrees of freedom, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, df, loc, scale)
    end function chi_logpdf

    pure elemental function chi_cdf(x, df, loc, scale) result(y)
        !! Evaluate native chi cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: df !! degrees of freedom, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, df, loc, scale)
    end function chi_cdf

    pure elemental function chi_sf(x, df, loc, scale) result(y)
        !! Evaluate native chi sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: df !! degrees of freedom, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, df, loc, scale)
    end function chi_sf

    pure elemental function chi_logcdf(x, df, loc, scale) result(y)
        !! Evaluate native chi logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: df !! degrees of freedom, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, df, loc, scale)
    end function chi_logcdf

    pure elemental function chi_logsf(x, df, loc, scale) result(y)
        !! Evaluate native chi logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: df !! degrees of freedom, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, df, loc, scale)
    end function chi_logsf

    pure elemental function chi_ppf(q, df, loc, scale) result(y)
        !! Evaluate native chi ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: df !! degrees of freedom, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, df, loc, scale)
    end function chi_ppf

    pure elemental function chi_isf(q, df, loc, scale) result(y)
        !! Evaluate native chi isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: df !! degrees of freedom, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, df, loc, scale)
    end function chi_isf
end module scifort_chi_probability_bridge
