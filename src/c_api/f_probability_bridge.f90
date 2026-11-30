! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_f_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_f_distribution, only : &
        native_pdf => f_pdf, &
        native_logpdf => f_logpdf, &
        native_cdf => f_cdf, &
        native_sf => f_sf, &
        native_logcdf => f_logcdf, &
        native_logsf => f_logsf, &
        native_ppf => f_ppf, &
        native_isf => f_isf
    implicit none
    private
    public :: f_pdf
    public :: f_logpdf
    public :: f_cdf
    public :: f_sf
    public :: f_logcdf
    public :: f_logsf
    public :: f_ppf
    public :: f_isf
contains

    pure elemental function f_pdf(x, dfn, dfd, loc, scale) result(y)
        !! Evaluate native f pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: dfn !! numerator degrees of freedom, finite and > 0
        real(dp), intent(in) :: dfd !! denominator degrees of freedom, finite and > 0
        real(dp), intent(in) :: loc !! lower end of the support
        real(dp), intent(in) :: scale !! scale, > 0
        real(dp) :: y

        y = native_pdf(x, dfn, dfd, loc, scale)
    end function f_pdf

    pure elemental function f_logpdf(x, dfn, dfd, loc, scale) result(y)
        !! Evaluate native f logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: dfn !! numerator degrees of freedom, finite and > 0
        real(dp), intent(in) :: dfd !! denominator degrees of freedom, finite and > 0
        real(dp), intent(in) :: loc !! lower end of the support
        real(dp), intent(in) :: scale !! scale, > 0
        real(dp) :: y

        y = native_logpdf(x, dfn, dfd, loc, scale)
    end function f_logpdf

    pure elemental function f_cdf(x, dfn, dfd, loc, scale) result(y)
        !! Evaluate native f cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: dfn !! numerator degrees of freedom, finite and > 0
        real(dp), intent(in) :: dfd !! denominator degrees of freedom, finite and > 0
        real(dp), intent(in) :: loc !! lower end of the support
        real(dp), intent(in) :: scale !! scale, > 0
        real(dp) :: y

        y = native_cdf(x, dfn, dfd, loc, scale)
    end function f_cdf

    pure elemental function f_sf(x, dfn, dfd, loc, scale) result(y)
        !! Evaluate native f sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: dfn !! numerator degrees of freedom, finite and > 0
        real(dp), intent(in) :: dfd !! denominator degrees of freedom, finite and > 0
        real(dp), intent(in) :: loc !! lower end of the support
        real(dp), intent(in) :: scale !! scale, > 0
        real(dp) :: y

        y = native_sf(x, dfn, dfd, loc, scale)
    end function f_sf

    pure elemental function f_logcdf(x, dfn, dfd, loc, scale) result(y)
        !! Evaluate native f logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: dfn !! numerator degrees of freedom, finite and > 0
        real(dp), intent(in) :: dfd !! denominator degrees of freedom, finite and > 0
        real(dp), intent(in) :: loc !! lower end of the support
        real(dp), intent(in) :: scale !! scale, > 0
        real(dp) :: y

        y = native_logcdf(x, dfn, dfd, loc, scale)
    end function f_logcdf

    pure elemental function f_logsf(x, dfn, dfd, loc, scale) result(y)
        !! Evaluate native f logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: dfn !! numerator degrees of freedom, finite and > 0
        real(dp), intent(in) :: dfd !! denominator degrees of freedom, finite and > 0
        real(dp), intent(in) :: loc !! lower end of the support
        real(dp), intent(in) :: scale !! scale, > 0
        real(dp) :: y

        y = native_logsf(x, dfn, dfd, loc, scale)
    end function f_logsf

    pure elemental function f_ppf(q, dfn, dfd, loc, scale) result(y)
        !! Evaluate native f ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: dfn !! numerator degrees of freedom, finite and > 0
        real(dp), intent(in) :: dfd !! denominator degrees of freedom, finite and > 0
        real(dp), intent(in) :: loc !! lower end of the support
        real(dp), intent(in) :: scale !! scale, > 0
        real(dp) :: y

        y = native_ppf(q, dfn, dfd, loc, scale)
    end function f_ppf

    pure elemental function f_isf(q, dfn, dfd, loc, scale) result(y)
        !! Evaluate native f isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: dfn !! numerator degrees of freedom, finite and > 0
        real(dp), intent(in) :: dfd !! denominator degrees of freedom, finite and > 0
        real(dp), intent(in) :: loc !! lower end of the support
        real(dp), intent(in) :: scale !! scale, > 0
        real(dp) :: y

        y = native_isf(q, dfn, dfd, loc, scale)
    end function f_isf
end module scifort_f_probability_bridge
