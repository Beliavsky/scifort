! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_levy_l_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_levy_l, only : &
        native_pdf => levy_l_pdf, &
        native_logpdf => levy_l_logpdf, &
        native_cdf => levy_l_cdf, &
        native_sf => levy_l_sf, &
        native_logcdf => levy_l_logcdf, &
        native_logsf => levy_l_logsf, &
        native_ppf => levy_l_ppf, &
        native_isf => levy_l_isf
    implicit none
    private
    public :: levy_l_pdf
    public :: levy_l_logpdf
    public :: levy_l_cdf
    public :: levy_l_sf
    public :: levy_l_logcdf
    public :: levy_l_logsf
    public :: levy_l_ppf
    public :: levy_l_isf
contains

    pure elemental function levy_l_pdf(x, loc, scale) result(y)
        !! Evaluate native levy_l pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: loc !! upper support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_pdf(x, loc, scale)
    end function levy_l_pdf

    pure elemental function levy_l_logpdf(x, loc, scale) result(y)
        !! Evaluate native levy_l logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: loc !! upper support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logpdf(x, loc, scale)
    end function levy_l_logpdf

    pure elemental function levy_l_cdf(x, loc, scale) result(y)
        !! Evaluate native levy_l cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: loc !! upper support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_cdf(x, loc, scale)
    end function levy_l_cdf

    pure elemental function levy_l_sf(x, loc, scale) result(y)
        !! Evaluate native levy_l sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: loc !! upper support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_sf(x, loc, scale)
    end function levy_l_sf

    pure elemental function levy_l_logcdf(x, loc, scale) result(y)
        !! Evaluate native levy_l logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: loc !! upper support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logcdf(x, loc, scale)
    end function levy_l_logcdf

    pure elemental function levy_l_logsf(x, loc, scale) result(y)
        !! Evaluate native levy_l logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: loc !! upper support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logsf(x, loc, scale)
    end function levy_l_logsf

    pure elemental function levy_l_ppf(q, loc, scale) result(y)
        !! Evaluate native levy_l ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! upper support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_ppf(q, loc, scale)
    end function levy_l_ppf

    pure elemental function levy_l_isf(q, loc, scale) result(y)
        !! Evaluate native levy_l isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! upper support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_isf(q, loc, scale)
    end function levy_l_isf
end module scifort_levy_l_probability_bridge
