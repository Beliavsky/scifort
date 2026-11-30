! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_levy_stable_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_levy_stable, only : &
        native_pdf => levy_stable_pdf, &
        native_logpdf => levy_stable_logpdf, &
        native_cdf => levy_stable_cdf, &
        native_sf => levy_stable_sf, &
        native_logcdf => levy_stable_logcdf, &
        native_logsf => levy_stable_logsf, &
        native_ppf => levy_stable_ppf, &
        native_isf => levy_stable_isf
    implicit none
    private
    public :: levy_stable_pdf
    public :: levy_stable_logpdf
    public :: levy_stable_cdf
    public :: levy_stable_sf
    public :: levy_stable_logcdf
    public :: levy_stable_logsf
    public :: levy_stable_ppf
    public :: levy_stable_isf
contains

    pure elemental function levy_stable_pdf(x, alpha, beta, loc, scale) result(y)
        !! Evaluate native levy_stable pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: alpha !! stability shape parameter in (0,2]
        real(dp), intent(in) :: beta !! skewness shape parameter in [-1,1]
        real(dp), intent(in) :: loc !! S1 location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, alpha, beta, loc, scale)
    end function levy_stable_pdf

    pure elemental function levy_stable_logpdf(x, alpha, beta, loc, scale) result(y)
        !! Evaluate native levy_stable logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: alpha !! stability shape parameter in (0,2]
        real(dp), intent(in) :: beta !! skewness shape parameter in [-1,1]
        real(dp), intent(in) :: loc !! S1 location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, alpha, beta, loc, scale)
    end function levy_stable_logpdf

    pure elemental function levy_stable_cdf(x, alpha, beta, loc, scale) result(y)
        !! Evaluate native levy_stable cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of lower-tail probability P(X <= x)
        real(dp), intent(in) :: alpha !! stability shape parameter in (0,2]
        real(dp), intent(in) :: beta !! skewness shape parameter in [-1,1]
        real(dp), intent(in) :: loc !! S1 location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, alpha, beta, loc, scale)
    end function levy_stable_cdf

    pure elemental function levy_stable_sf(x, alpha, beta, loc, scale) result(y)
        !! Evaluate native levy_stable sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of upper-tail probability P(X > x)
        real(dp), intent(in) :: alpha !! stability shape parameter in (0,2]
        real(dp), intent(in) :: beta !! skewness shape parameter in [-1,1]
        real(dp), intent(in) :: loc !! S1 location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, alpha, beta, loc, scale)
    end function levy_stable_sf

    pure elemental function levy_stable_logcdf(x, alpha, beta, loc, scale) result(y)
        !! Evaluate native levy_stable logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: alpha !! stability shape parameter in (0,2]
        real(dp), intent(in) :: beta !! skewness shape parameter in [-1,1]
        real(dp), intent(in) :: loc !! S1 location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, alpha, beta, loc, scale)
    end function levy_stable_logcdf

    pure elemental function levy_stable_logsf(x, alpha, beta, loc, scale) result(y)
        !! Evaluate native levy_stable logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: alpha !! stability shape parameter in (0,2]
        real(dp), intent(in) :: beta !! skewness shape parameter in [-1,1]
        real(dp), intent(in) :: loc !! S1 location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, alpha, beta, loc, scale)
    end function levy_stable_logsf

    pure elemental function levy_stable_ppf(q, alpha, beta, loc, scale) result(y)
        !! Evaluate native levy_stable ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: alpha !! stability shape parameter in (0,2]
        real(dp), intent(in) :: beta !! skewness shape parameter in [-1,1]
        real(dp), intent(in) :: loc !! S1 location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, alpha, beta, loc, scale)
    end function levy_stable_ppf

    pure elemental function levy_stable_isf(q, alpha, beta, loc, scale) result(y)
        !! Evaluate native levy_stable isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: alpha !! stability shape parameter in (0,2]
        real(dp), intent(in) :: beta !! skewness shape parameter in [-1,1]
        real(dp), intent(in) :: loc !! S1 location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, alpha, beta, loc, scale)
    end function levy_stable_isf
end module scifort_levy_stable_probability_bridge
