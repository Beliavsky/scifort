! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_cosine_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_cosine, only : &
        native_pdf => cosine_pdf, &
        native_logpdf => cosine_logpdf, &
        native_cdf => cosine_cdf, &
        native_sf => cosine_sf, &
        native_logcdf => cosine_logcdf, &
        native_logsf => cosine_logsf, &
        native_ppf => cosine_ppf, &
        native_isf => cosine_isf
    implicit none
    private
    public :: cosine_pdf
    public :: cosine_logpdf
    public :: cosine_cdf
    public :: cosine_sf
    public :: cosine_logcdf
    public :: cosine_logsf
    public :: cosine_ppf
    public :: cosine_isf
contains

    pure elemental function cosine_pdf(x, loc, scale) result(y)
        !! Evaluate native cosine pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_pdf(x, loc, scale)
    end function cosine_pdf

    pure elemental function cosine_logpdf(x, loc, scale) result(y)
        !! Evaluate native cosine logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logpdf(x, loc, scale)
    end function cosine_logpdf

    pure elemental function cosine_cdf(x, loc, scale) result(y)
        !! Evaluate native cosine cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_cdf(x, loc, scale)
    end function cosine_cdf

    pure elemental function cosine_sf(x, loc, scale) result(y)
        !! Evaluate native cosine sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_sf(x, loc, scale)
    end function cosine_sf

    pure elemental function cosine_logcdf(x, loc, scale) result(y)
        !! Evaluate native cosine logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logcdf(x, loc, scale)
    end function cosine_logcdf

    pure elemental function cosine_logsf(x, loc, scale) result(y)
        !! Evaluate native cosine logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logsf(x, loc, scale)
    end function cosine_logsf

    pure elemental function cosine_ppf(q, loc, scale) result(y)
        !! Evaluate native cosine ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_ppf(q, loc, scale)
    end function cosine_ppf

    pure elemental function cosine_isf(q, loc, scale) result(y)
        !! Evaluate native cosine isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_isf(q, loc, scale)
    end function cosine_isf
end module scifort_cosine_probability_bridge
