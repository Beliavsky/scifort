! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_kappa4_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_kappa4, only : &
        native_pdf => kappa4_pdf, &
        native_logpdf => kappa4_logpdf, &
        native_cdf => kappa4_cdf, &
        native_sf => kappa4_sf, &
        native_logcdf => kappa4_logcdf, &
        native_logsf => kappa4_logsf, &
        native_ppf => kappa4_ppf, &
        native_isf => kappa4_isf
    implicit none
    private
    public :: kappa4_pdf
    public :: kappa4_logpdf
    public :: kappa4_cdf
    public :: kappa4_sf
    public :: kappa4_logcdf
    public :: kappa4_logsf
    public :: kappa4_ppf
    public :: kappa4_isf
contains

    pure elemental function kappa4_pdf(x, h, k, loc, scale) result(y)
        !! Evaluate native kappa4 pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: h !! finite first kappa shape parameter
        real(dp), intent(in) :: k !! finite second kappa shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, h, k, loc, scale)
    end function kappa4_pdf

    pure elemental function kappa4_logpdf(x, h, k, loc, scale) result(y)
        !! Evaluate native kappa4 logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: h !! finite first kappa shape parameter
        real(dp), intent(in) :: k !! finite second kappa shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, h, k, loc, scale)
    end function kappa4_logpdf

    pure elemental function kappa4_cdf(x, h, k, loc, scale) result(y)
        !! Evaluate native kappa4 cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: h !! finite first kappa shape parameter
        real(dp), intent(in) :: k !! finite second kappa shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, h, k, loc, scale)
    end function kappa4_cdf

    pure elemental function kappa4_sf(x, h, k, loc, scale) result(y)
        !! Evaluate native kappa4 sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: h !! finite first kappa shape parameter
        real(dp), intent(in) :: k !! finite second kappa shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, h, k, loc, scale)
    end function kappa4_sf

    pure elemental function kappa4_logcdf(x, h, k, loc, scale) result(y)
        !! Evaluate native kappa4 logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: h !! finite first kappa shape parameter
        real(dp), intent(in) :: k !! finite second kappa shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, h, k, loc, scale)
    end function kappa4_logcdf

    pure elemental function kappa4_logsf(x, h, k, loc, scale) result(y)
        !! Evaluate native kappa4 logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: h !! finite first kappa shape parameter
        real(dp), intent(in) :: k !! finite second kappa shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, h, k, loc, scale)
    end function kappa4_logsf

    pure elemental function kappa4_ppf(q, h, k, loc, scale) result(y)
        !! Evaluate native kappa4 ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: h !! finite first kappa shape parameter
        real(dp), intent(in) :: k !! finite second kappa shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, h, k, loc, scale)
    end function kappa4_ppf

    pure elemental function kappa4_isf(q, h, k, loc, scale) result(y)
        !! Evaluate native kappa4 isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: h !! finite first kappa shape parameter
        real(dp), intent(in) :: k !! finite second kappa shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, h, k, loc, scale)
    end function kappa4_isf
end module scifort_kappa4_probability_bridge
