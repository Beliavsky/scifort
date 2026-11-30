! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_tukeylambda_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_tukeylambda, only : &
        native_pdf => tukeylambda_pdf, &
        native_logpdf => tukeylambda_logpdf, &
        native_cdf => tukeylambda_cdf, &
        native_sf => tukeylambda_sf, &
        native_logcdf => tukeylambda_logcdf, &
        native_logsf => tukeylambda_logsf, &
        native_ppf => tukeylambda_ppf, &
        native_isf => tukeylambda_isf
    implicit none
    private
    public :: tukeylambda_pdf
    public :: tukeylambda_logpdf
    public :: tukeylambda_cdf
    public :: tukeylambda_sf
    public :: tukeylambda_logcdf
    public :: tukeylambda_logsf
    public :: tukeylambda_ppf
    public :: tukeylambda_isf
contains

    pure elemental function tukeylambda_pdf(x, lam, loc, scale) result(y)
        !! Evaluate native tukeylambda pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: lam !! finite Tukey lambda shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, lam, loc, scale)
    end function tukeylambda_pdf

    pure elemental function tukeylambda_logpdf(x, lam, loc, scale) result(y)
        !! Evaluate native tukeylambda logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: lam !! finite Tukey lambda shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, lam, loc, scale)
    end function tukeylambda_logpdf

    pure elemental function tukeylambda_cdf(x, lam, loc, scale) result(y)
        !! Evaluate native tukeylambda cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of lower-tail probability P(X <= x)
        real(dp), intent(in) :: lam !! finite Tukey lambda shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, lam, loc, scale)
    end function tukeylambda_cdf

    pure elemental function tukeylambda_sf(x, lam, loc, scale) result(y)
        !! Evaluate native tukeylambda sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of upper-tail probability P(X > x)
        real(dp), intent(in) :: lam !! finite Tukey lambda shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, lam, loc, scale)
    end function tukeylambda_sf

    pure elemental function tukeylambda_logcdf(x, lam, loc, scale) result(y)
        !! Evaluate native tukeylambda logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: lam !! finite Tukey lambda shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, lam, loc, scale)
    end function tukeylambda_logcdf

    pure elemental function tukeylambda_logsf(x, lam, loc, scale) result(y)
        !! Evaluate native tukeylambda logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: lam !! finite Tukey lambda shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, lam, loc, scale)
    end function tukeylambda_logsf

    pure elemental function tukeylambda_ppf(q, lam, loc, scale) result(y)
        !! Evaluate native tukeylambda ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: lam !! finite Tukey lambda shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, lam, loc, scale)
    end function tukeylambda_ppf

    pure elemental function tukeylambda_isf(q, lam, loc, scale) result(y)
        !! Evaluate native tukeylambda isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: lam !! finite Tukey lambda shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, lam, loc, scale)
    end function tukeylambda_isf
end module scifort_tukeylambda_probability_bridge
