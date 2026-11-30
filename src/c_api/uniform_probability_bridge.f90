! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_uniform_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_uniform, only : &
        native_pdf => uniform_pdf, &
        native_logpdf => uniform_logpdf, &
        native_cdf => uniform_cdf, &
        native_sf => uniform_sf, &
        native_logcdf => uniform_logcdf, &
        native_logsf => uniform_logsf, &
        native_ppf => uniform_ppf, &
        native_isf => uniform_isf
    implicit none
    private
    public :: uniform_pdf
    public :: uniform_logpdf
    public :: uniform_cdf
    public :: uniform_sf
    public :: uniform_logcdf
    public :: uniform_logsf
    public :: uniform_ppf
    public :: uniform_isf
contains

    pure elemental function uniform_pdf(x, loc, scale) result(y)
        !! Evaluate native uniform pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: loc !! lower end of the support; required at this boundary
        real(dp), intent(in) :: scale !! width of the support, > 0; required at this boundary
        real(dp) :: y

        y = native_pdf(x, loc, scale)
    end function uniform_pdf

    pure elemental function uniform_logpdf(x, loc, scale) result(y)
        !! Evaluate native uniform logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: loc !! lower end of the support; required at this boundary
        real(dp), intent(in) :: scale !! width of the support, > 0; required at this boundary
        real(dp) :: y

        y = native_logpdf(x, loc, scale)
    end function uniform_logpdf

    pure elemental function uniform_cdf(x, loc, scale) result(y)
        !! Evaluate native uniform cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: loc !! lower end of the support; required at this boundary
        real(dp), intent(in) :: scale !! width of the support, > 0; required at this boundary
        real(dp) :: y

        y = native_cdf(x, loc, scale)
    end function uniform_cdf

    pure elemental function uniform_sf(x, loc, scale) result(y)
        !! Evaluate native uniform sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: loc !! lower end of the support; required at this boundary
        real(dp), intent(in) :: scale !! width of the support, > 0; required at this boundary
        real(dp) :: y

        y = native_sf(x, loc, scale)
    end function uniform_sf

    pure elemental function uniform_logcdf(x, loc, scale) result(y)
        !! Evaluate native uniform logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: loc !! lower end of the support; required at this boundary
        real(dp), intent(in) :: scale !! width of the support, > 0; required at this boundary
        real(dp) :: y

        y = native_logcdf(x, loc, scale)
    end function uniform_logcdf

    pure elemental function uniform_logsf(x, loc, scale) result(y)
        !! Evaluate native uniform logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: loc !! lower end of the support; required at this boundary
        real(dp), intent(in) :: scale !! width of the support, > 0; required at this boundary
        real(dp) :: y

        y = native_logsf(x, loc, scale)
    end function uniform_logsf

    pure elemental function uniform_ppf(q, loc, scale) result(y)
        !! Evaluate native uniform ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! lower end of the support; required at this boundary
        real(dp), intent(in) :: scale !! width of the support, > 0; required at this boundary
        real(dp) :: y

        y = native_ppf(q, loc, scale)
    end function uniform_ppf

    pure elemental function uniform_isf(q, loc, scale) result(y)
        !! Evaluate native uniform isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! lower end of the support; required at this boundary
        real(dp), intent(in) :: scale !! width of the support, > 0; required at this boundary
        real(dp) :: y

        y = native_isf(q, loc, scale)
    end function uniform_isf
end module scifort_uniform_probability_bridge
