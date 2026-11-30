! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_anglit_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_anglit, only : &
        native_pdf => anglit_pdf, &
        native_logpdf => anglit_logpdf, &
        native_cdf => anglit_cdf, &
        native_sf => anglit_sf, &
        native_logcdf => anglit_logcdf, &
        native_logsf => anglit_logsf, &
        native_ppf => anglit_ppf, &
        native_isf => anglit_isf
    implicit none
    private
    public :: anglit_pdf
    public :: anglit_logpdf
    public :: anglit_cdf
    public :: anglit_sf
    public :: anglit_logcdf
    public :: anglit_logsf
    public :: anglit_ppf
    public :: anglit_isf
contains

    pure elemental function anglit_pdf(x, loc, scale) result(y)
        !! Evaluate native anglit pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_pdf(x, loc, scale)
    end function anglit_pdf

    pure elemental function anglit_logpdf(x, loc, scale) result(y)
        !! Evaluate native anglit logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logpdf(x, loc, scale)
    end function anglit_logpdf

    pure elemental function anglit_cdf(x, loc, scale) result(y)
        !! Evaluate native anglit cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_cdf(x, loc, scale)
    end function anglit_cdf

    pure elemental function anglit_sf(x, loc, scale) result(y)
        !! Evaluate native anglit sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_sf(x, loc, scale)
    end function anglit_sf

    pure elemental function anglit_logcdf(x, loc, scale) result(y)
        !! Evaluate native anglit logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logcdf(x, loc, scale)
    end function anglit_logcdf

    pure elemental function anglit_logsf(x, loc, scale) result(y)
        !! Evaluate native anglit logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logsf(x, loc, scale)
    end function anglit_logsf

    pure elemental function anglit_ppf(q, loc, scale) result(y)
        !! Evaluate native anglit ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_ppf(q, loc, scale)
    end function anglit_ppf

    pure elemental function anglit_isf(q, loc, scale) result(y)
        !! Evaluate native anglit isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_isf(q, loc, scale)
    end function anglit_isf
end module scifort_anglit_probability_bridge
