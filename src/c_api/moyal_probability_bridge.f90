! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_moyal_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_moyal, only : &
        native_pdf => moyal_pdf, &
        native_logpdf => moyal_logpdf, &
        native_cdf => moyal_cdf, &
        native_sf => moyal_sf, &
        native_logcdf => moyal_logcdf, &
        native_logsf => moyal_logsf, &
        native_ppf => moyal_ppf, &
        native_isf => moyal_isf
    implicit none
    private
    public :: moyal_pdf
    public :: moyal_logpdf
    public :: moyal_cdf
    public :: moyal_sf
    public :: moyal_logcdf
    public :: moyal_logsf
    public :: moyal_ppf
    public :: moyal_isf
contains

    pure elemental function moyal_pdf(x, loc, scale) result(y)
        !! Evaluate native moyal pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_pdf(x, loc, scale)
    end function moyal_pdf

    pure elemental function moyal_logpdf(x, loc, scale) result(y)
        !! Evaluate native moyal logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logpdf(x, loc, scale)
    end function moyal_logpdf

    pure elemental function moyal_cdf(x, loc, scale) result(y)
        !! Evaluate native moyal cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_cdf(x, loc, scale)
    end function moyal_cdf

    pure elemental function moyal_sf(x, loc, scale) result(y)
        !! Evaluate native moyal sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_sf(x, loc, scale)
    end function moyal_sf

    pure elemental function moyal_logcdf(x, loc, scale) result(y)
        !! Evaluate native moyal logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logcdf(x, loc, scale)
    end function moyal_logcdf

    pure elemental function moyal_logsf(x, loc, scale) result(y)
        !! Evaluate native moyal logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logsf(x, loc, scale)
    end function moyal_logsf

    pure elemental function moyal_ppf(q, loc, scale) result(y)
        !! Evaluate native moyal ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_ppf(q, loc, scale)
    end function moyal_ppf

    pure elemental function moyal_isf(q, loc, scale) result(y)
        !! Evaluate native moyal isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_isf(q, loc, scale)
    end function moyal_isf
end module scifort_moyal_probability_bridge
