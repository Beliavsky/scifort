! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_landau_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_landau, only : &
        native_pdf => landau_pdf, &
        native_logpdf => landau_logpdf, &
        native_cdf => landau_cdf, &
        native_sf => landau_sf, &
        native_logcdf => landau_logcdf, &
        native_logsf => landau_logsf, &
        native_ppf => landau_ppf, &
        native_isf => landau_isf
    implicit none
    private
    public :: landau_pdf
    public :: landau_logpdf
    public :: landau_cdf
    public :: landau_sf
    public :: landau_logcdf
    public :: landau_logsf
    public :: landau_ppf
    public :: landau_isf
contains

    pure elemental function landau_pdf(x, loc, scale) result(y)
        !! Evaluate native landau pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_pdf(x, loc, scale)
    end function landau_pdf

    pure elemental function landau_logpdf(x, loc, scale) result(y)
        !! Evaluate native landau logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logpdf(x, loc, scale)
    end function landau_logpdf

    pure elemental function landau_cdf(x, loc, scale) result(y)
        !! Evaluate native landau cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of lower-tail probability P(X <= x)
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_cdf(x, loc, scale)
    end function landau_cdf

    pure elemental function landau_sf(x, loc, scale) result(y)
        !! Evaluate native landau sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of upper-tail probability P(X > x)
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_sf(x, loc, scale)
    end function landau_sf

    pure elemental function landau_logcdf(x, loc, scale) result(y)
        !! Evaluate native landau logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logcdf(x, loc, scale)
    end function landau_logcdf

    pure elemental function landau_logsf(x, loc, scale) result(y)
        !! Evaluate native landau logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logsf(x, loc, scale)
    end function landau_logsf

    pure elemental function landau_ppf(q, loc, scale) result(y)
        !! Evaluate native landau ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail q in [0,1]
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_ppf(q, loc, scale)
    end function landau_ppf

    pure elemental function landau_isf(q, loc, scale) result(y)
        !! Evaluate native landau isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail q in [0,1]
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_isf(q, loc, scale)
    end function landau_isf
end module scifort_landau_probability_bridge
