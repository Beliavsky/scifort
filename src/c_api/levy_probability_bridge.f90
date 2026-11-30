! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_levy_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_levy, only : &
        native_pdf => levy_pdf, &
        native_logpdf => levy_logpdf, &
        native_cdf => levy_cdf, &
        native_sf => levy_sf, &
        native_logcdf => levy_logcdf, &
        native_logsf => levy_logsf, &
        native_ppf => levy_ppf, &
        native_isf => levy_isf
    implicit none
    private
    public :: levy_pdf
    public :: levy_logpdf
    public :: levy_cdf
    public :: levy_sf
    public :: levy_logcdf
    public :: levy_logsf
    public :: levy_ppf
    public :: levy_isf
contains

    pure elemental function levy_pdf(x, loc, scale) result(y)
        !! Evaluate native levy pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_pdf(x, loc, scale)
    end function levy_pdf

    pure elemental function levy_logpdf(x, loc, scale) result(y)
        !! Evaluate native levy logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logpdf(x, loc, scale)
    end function levy_logpdf

    pure elemental function levy_cdf(x, loc, scale) result(y)
        !! Evaluate native levy cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_cdf(x, loc, scale)
    end function levy_cdf

    pure elemental function levy_sf(x, loc, scale) result(y)
        !! Evaluate native levy sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_sf(x, loc, scale)
    end function levy_sf

    pure elemental function levy_logcdf(x, loc, scale) result(y)
        !! Evaluate native levy logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logcdf(x, loc, scale)
    end function levy_logcdf

    pure elemental function levy_logsf(x, loc, scale) result(y)
        !! Evaluate native levy logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logsf(x, loc, scale)
    end function levy_logsf

    pure elemental function levy_ppf(q, loc, scale) result(y)
        !! Evaluate native levy ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_ppf(q, loc, scale)
    end function levy_ppf

    pure elemental function levy_isf(q, loc, scale) result(y)
        !! Evaluate native levy isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_isf(q, loc, scale)
    end function levy_isf
end module scifort_levy_probability_bridge
