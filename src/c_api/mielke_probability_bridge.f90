! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_mielke_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_mielke, only : &
        native_pdf => mielke_pdf, &
        native_logpdf => mielke_logpdf, &
        native_cdf => mielke_cdf, &
        native_sf => mielke_sf, &
        native_logcdf => mielke_logcdf, &
        native_logsf => mielke_logsf, &
        native_ppf => mielke_ppf, &
        native_isf => mielke_isf
    implicit none
    private
    public :: mielke_pdf
    public :: mielke_logpdf
    public :: mielke_cdf
    public :: mielke_sf
    public :: mielke_logcdf
    public :: mielke_logsf
    public :: mielke_ppf
    public :: mielke_isf
contains

    pure elemental function mielke_pdf(x, k, s, loc, scale) result(y)
        !! Evaluate native mielke pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: k !! positive finite beta-kappa first shape parameter
        real(dp), intent(in) :: s !! positive finite beta-kappa second shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, k, s, loc, scale)
    end function mielke_pdf

    pure elemental function mielke_logpdf(x, k, s, loc, scale) result(y)
        !! Evaluate native mielke logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: k !! positive finite beta-kappa first shape parameter
        real(dp), intent(in) :: s !! positive finite beta-kappa second shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, k, s, loc, scale)
    end function mielke_logpdf

    pure elemental function mielke_cdf(x, k, s, loc, scale) result(y)
        !! Evaluate native mielke cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: k !! positive finite beta-kappa first shape parameter
        real(dp), intent(in) :: s !! positive finite beta-kappa second shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, k, s, loc, scale)
    end function mielke_cdf

    pure elemental function mielke_sf(x, k, s, loc, scale) result(y)
        !! Evaluate native mielke sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: k !! positive finite beta-kappa first shape parameter
        real(dp), intent(in) :: s !! positive finite beta-kappa second shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, k, s, loc, scale)
    end function mielke_sf

    pure elemental function mielke_logcdf(x, k, s, loc, scale) result(y)
        !! Evaluate native mielke logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: k !! positive finite beta-kappa first shape parameter
        real(dp), intent(in) :: s !! positive finite beta-kappa second shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, k, s, loc, scale)
    end function mielke_logcdf

    pure elemental function mielke_logsf(x, k, s, loc, scale) result(y)
        !! Evaluate native mielke logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: k !! positive finite beta-kappa first shape parameter
        real(dp), intent(in) :: s !! positive finite beta-kappa second shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, k, s, loc, scale)
    end function mielke_logsf

    pure elemental function mielke_ppf(q, k, s, loc, scale) result(y)
        !! Evaluate native mielke ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: k !! positive finite beta-kappa first shape parameter
        real(dp), intent(in) :: s !! positive finite beta-kappa second shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, k, s, loc, scale)
    end function mielke_ppf

    pure elemental function mielke_isf(q, k, s, loc, scale) result(y)
        !! Evaluate native mielke isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: k !! positive finite beta-kappa first shape parameter
        real(dp), intent(in) :: s !! positive finite beta-kappa second shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, k, s, loc, scale)
    end function mielke_isf
end module scifort_mielke_probability_bridge
