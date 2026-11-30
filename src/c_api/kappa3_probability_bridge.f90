! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_kappa3_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_kappa3, only : &
        native_pdf => kappa3_pdf, &
        native_logpdf => kappa3_logpdf, &
        native_cdf => kappa3_cdf, &
        native_sf => kappa3_sf, &
        native_logcdf => kappa3_logcdf, &
        native_logsf => kappa3_logsf, &
        native_ppf => kappa3_ppf, &
        native_isf => kappa3_isf
    implicit none
    private
    public :: kappa3_pdf
    public :: kappa3_logpdf
    public :: kappa3_cdf
    public :: kappa3_sf
    public :: kappa3_logcdf
    public :: kappa3_logsf
    public :: kappa3_ppf
    public :: kappa3_isf
contains

    pure elemental function kappa3_pdf(x, a, loc, scale) result(y)
        !! Evaluate native kappa3 pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: a !! positive finite kappa shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, a, loc, scale)
    end function kappa3_pdf

    pure elemental function kappa3_logpdf(x, a, loc, scale) result(y)
        !! Evaluate native kappa3 logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: a !! positive finite kappa shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, a, loc, scale)
    end function kappa3_logpdf

    pure elemental function kappa3_cdf(x, a, loc, scale) result(y)
        !! Evaluate native kappa3 cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: a !! positive finite kappa shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, a, loc, scale)
    end function kappa3_cdf

    pure elemental function kappa3_sf(x, a, loc, scale) result(y)
        !! Evaluate native kappa3 sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: a !! positive finite kappa shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, a, loc, scale)
    end function kappa3_sf

    pure elemental function kappa3_logcdf(x, a, loc, scale) result(y)
        !! Evaluate native kappa3 logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: a !! positive finite kappa shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, a, loc, scale)
    end function kappa3_logcdf

    pure elemental function kappa3_logsf(x, a, loc, scale) result(y)
        !! Evaluate native kappa3 logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: a !! positive finite kappa shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, a, loc, scale)
    end function kappa3_logsf

    pure elemental function kappa3_ppf(q, a, loc, scale) result(y)
        !! Evaluate native kappa3 ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: a !! positive finite kappa shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, a, loc, scale)
    end function kappa3_ppf

    pure elemental function kappa3_isf(q, a, loc, scale) result(y)
        !! Evaluate native kappa3 isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: a !! positive finite kappa shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, a, loc, scale)
    end function kappa3_isf
end module scifort_kappa3_probability_bridge
