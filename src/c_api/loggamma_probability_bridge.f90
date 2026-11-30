! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_loggamma_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_loggamma, only : &
        native_pdf => loggamma_pdf, &
        native_logpdf => loggamma_logpdf, &
        native_cdf => loggamma_cdf, &
        native_sf => loggamma_sf, &
        native_logcdf => loggamma_logcdf, &
        native_logsf => loggamma_logsf, &
        native_ppf => loggamma_ppf, &
        native_isf => loggamma_isf
    implicit none
    private
    public :: loggamma_pdf
    public :: loggamma_logpdf
    public :: loggamma_cdf
    public :: loggamma_sf
    public :: loggamma_logcdf
    public :: loggamma_logsf
    public :: loggamma_ppf
    public :: loggamma_isf
contains

    pure elemental function loggamma_pdf(x, c, loc, scale) result(y)
        !! Evaluate native loggamma pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: c !! positive log-gamma shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, c, loc, scale)
    end function loggamma_pdf

    pure elemental function loggamma_logpdf(x, c, loc, scale) result(y)
        !! Evaluate native loggamma logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: c !! positive log-gamma shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, c, loc, scale)
    end function loggamma_logpdf

    pure elemental function loggamma_cdf(x, c, loc, scale) result(y)
        !! Evaluate native loggamma cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of P(X <= x)
        real(dp), intent(in) :: c !! positive log-gamma shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, c, loc, scale)
    end function loggamma_cdf

    pure elemental function loggamma_sf(x, c, loc, scale) result(y)
        !! Evaluate native loggamma sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of P(X > x)
        real(dp), intent(in) :: c !! positive log-gamma shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, c, loc, scale)
    end function loggamma_sf

    pure elemental function loggamma_logcdf(x, c, loc, scale) result(y)
        !! Evaluate native loggamma logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: c !! positive log-gamma shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, c, loc, scale)
    end function loggamma_logcdf

    pure elemental function loggamma_logsf(x, c, loc, scale) result(y)
        !! Evaluate native loggamma logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: c !! positive log-gamma shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, c, loc, scale)
    end function loggamma_logsf

    pure elemental function loggamma_ppf(q, c, loc, scale) result(y)
        !! Evaluate native loggamma ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: c !! positive log-gamma shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, c, loc, scale)
    end function loggamma_ppf

    pure elemental function loggamma_isf(q, c, loc, scale) result(y)
        !! Evaluate native loggamma isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: c !! positive log-gamma shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, c, loc, scale)
    end function loggamma_isf
end module scifort_loggamma_probability_bridge
