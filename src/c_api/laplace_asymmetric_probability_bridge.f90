! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_laplace_asymmetric_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_laplace_asymmetric, only : &
        native_pdf => laplace_asymmetric_pdf, &
        native_logpdf => laplace_asymmetric_logpdf, &
        native_cdf => laplace_asymmetric_cdf, &
        native_sf => laplace_asymmetric_sf, &
        native_logcdf => laplace_asymmetric_logcdf, &
        native_logsf => laplace_asymmetric_logsf, &
        native_ppf => laplace_asymmetric_ppf, &
        native_isf => laplace_asymmetric_isf
    implicit none
    private
    public :: laplace_asymmetric_pdf
    public :: laplace_asymmetric_logpdf
    public :: laplace_asymmetric_cdf
    public :: laplace_asymmetric_sf
    public :: laplace_asymmetric_logcdf
    public :: laplace_asymmetric_logsf
    public :: laplace_asymmetric_ppf
    public :: laplace_asymmetric_isf
contains

    pure elemental function laplace_asymmetric_pdf(x, kappa, loc, scale) result(y)
        !! Evaluate native laplace_asymmetric pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: kappa !! positive finite asymmetry parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, kappa, loc, scale)
    end function laplace_asymmetric_pdf

    pure elemental function laplace_asymmetric_logpdf(x, kappa, loc, scale) result(y)
        !! Evaluate native laplace_asymmetric logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: kappa !! positive finite asymmetry parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, kappa, loc, scale)
    end function laplace_asymmetric_logpdf

    pure elemental function laplace_asymmetric_cdf(x, kappa, loc, scale) result(y)
        !! Evaluate native laplace_asymmetric cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: kappa !! positive finite asymmetry parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, kappa, loc, scale)
    end function laplace_asymmetric_cdf

    pure elemental function laplace_asymmetric_sf(x, kappa, loc, scale) result(y)
        !! Evaluate native laplace_asymmetric sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: kappa !! positive finite asymmetry parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, kappa, loc, scale)
    end function laplace_asymmetric_sf

    pure elemental function laplace_asymmetric_logcdf(x, kappa, loc, scale) result(y)
        !! Evaluate native laplace_asymmetric logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: kappa !! positive finite asymmetry parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, kappa, loc, scale)
    end function laplace_asymmetric_logcdf

    pure elemental function laplace_asymmetric_logsf(x, kappa, loc, scale) result(y)
        !! Evaluate native laplace_asymmetric logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: kappa !! positive finite asymmetry parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, kappa, loc, scale)
    end function laplace_asymmetric_logsf

    pure elemental function laplace_asymmetric_ppf(q, kappa, loc, scale) result(y)
        !! Evaluate native laplace_asymmetric ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: kappa !! positive finite asymmetry parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, kappa, loc, scale)
    end function laplace_asymmetric_ppf

    pure elemental function laplace_asymmetric_isf(q, kappa, loc, scale) result(y)
        !! Evaluate native laplace_asymmetric isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: kappa !! positive finite asymmetry parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, kappa, loc, scale)
    end function laplace_asymmetric_isf
end module scifort_laplace_asymmetric_probability_bridge
