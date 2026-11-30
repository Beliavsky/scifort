! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_crystalball_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_crystalball, only : &
        native_pdf => crystalball_pdf, &
        native_logpdf => crystalball_logpdf, &
        native_cdf => crystalball_cdf, &
        native_sf => crystalball_sf, &
        native_logcdf => crystalball_logcdf, &
        native_logsf => crystalball_logsf, &
        native_ppf => crystalball_ppf, &
        native_isf => crystalball_isf
    implicit none
    private
    public :: crystalball_pdf
    public :: crystalball_logpdf
    public :: crystalball_cdf
    public :: crystalball_sf
    public :: crystalball_logcdf
    public :: crystalball_logsf
    public :: crystalball_ppf
    public :: crystalball_isf
contains

    pure elemental function crystalball_pdf(x, beta, m, loc, scale) result(y)
        !! Evaluate native crystalball pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: beta !! positive tail-transition magnitude
        real(dp), intent(in) :: m !! power-law exponent, > 1
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, beta, m, loc, scale)
    end function crystalball_pdf

    pure elemental function crystalball_logpdf(x, beta, m, loc, scale) result(y)
        !! Evaluate native crystalball logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: beta !! positive tail-transition magnitude
        real(dp), intent(in) :: m !! power-law exponent, > 1
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, beta, m, loc, scale)
    end function crystalball_logpdf

    pure elemental function crystalball_cdf(x, beta, m, loc, scale) result(y)
        !! Evaluate native crystalball cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: beta !! positive tail-transition magnitude
        real(dp), intent(in) :: m !! power-law exponent, > 1
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, beta, m, loc, scale)
    end function crystalball_cdf

    pure elemental function crystalball_sf(x, beta, m, loc, scale) result(y)
        !! Evaluate native crystalball sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: beta !! positive tail-transition magnitude
        real(dp), intent(in) :: m !! power-law exponent, > 1
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, beta, m, loc, scale)
    end function crystalball_sf

    pure elemental function crystalball_logcdf(x, beta, m, loc, scale) result(y)
        !! Evaluate native crystalball logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: beta !! positive tail-transition magnitude
        real(dp), intent(in) :: m !! power-law exponent, > 1
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, beta, m, loc, scale)
    end function crystalball_logcdf

    pure elemental function crystalball_logsf(x, beta, m, loc, scale) result(y)
        !! Evaluate native crystalball logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: beta !! positive tail-transition magnitude
        real(dp), intent(in) :: m !! power-law exponent, > 1
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, beta, m, loc, scale)
    end function crystalball_logsf

    pure elemental function crystalball_ppf(q, beta, m, loc, scale) result(y)
        !! Evaluate native crystalball ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: beta !! positive tail-transition magnitude
        real(dp), intent(in) :: m !! power-law exponent, > 1
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, beta, m, loc, scale)
    end function crystalball_ppf

    pure elemental function crystalball_isf(q, beta, m, loc, scale) result(y)
        !! Evaluate native crystalball isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: beta !! positive tail-transition magnitude
        real(dp), intent(in) :: m !! power-law exponent, > 1
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, beta, m, loc, scale)
    end function crystalball_isf
end module scifort_crystalball_probability_bridge
