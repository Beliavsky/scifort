! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_rel_breitwigner_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_rel_breitwigner, only : &
        native_pdf => rel_breitwigner_pdf, &
        native_logpdf => rel_breitwigner_logpdf, &
        native_cdf => rel_breitwigner_cdf, &
        native_sf => rel_breitwigner_sf, &
        native_logcdf => rel_breitwigner_logcdf, &
        native_logsf => rel_breitwigner_logsf, &
        native_ppf => rel_breitwigner_ppf, &
        native_isf => rel_breitwigner_isf
    implicit none
    private
    public :: rel_breitwigner_pdf
    public :: rel_breitwigner_logpdf
    public :: rel_breitwigner_cdf
    public :: rel_breitwigner_sf
    public :: rel_breitwigner_logcdf
    public :: rel_breitwigner_logsf
    public :: rel_breitwigner_ppf
    public :: rel_breitwigner_isf
contains

    pure elemental function rel_breitwigner_pdf(x, rho, loc, scale) result(y)
        !! Evaluate native rel_breitwigner pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: rho !! positive resonance-to-width ratio
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, rho, loc, scale)
    end function rel_breitwigner_pdf

    pure elemental function rel_breitwigner_logpdf(x, rho, loc, scale) result(y)
        !! Evaluate native rel_breitwigner logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: rho !! positive resonance-to-width ratio
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, rho, loc, scale)
    end function rel_breitwigner_logpdf

    pure elemental function rel_breitwigner_cdf(x, rho, loc, scale) result(y)
        !! Evaluate native rel_breitwigner cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: rho !! positive resonance-to-width ratio
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, rho, loc, scale)
    end function rel_breitwigner_cdf

    pure elemental function rel_breitwigner_sf(x, rho, loc, scale) result(y)
        !! Evaluate native rel_breitwigner sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: rho !! positive resonance-to-width ratio
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, rho, loc, scale)
    end function rel_breitwigner_sf

    pure elemental function rel_breitwigner_logcdf(x, rho, loc, scale) result(y)
        !! Evaluate native rel_breitwigner logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: rho !! positive resonance-to-width ratio
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, rho, loc, scale)
    end function rel_breitwigner_logcdf

    pure elemental function rel_breitwigner_logsf(x, rho, loc, scale) result(y)
        !! Evaluate native rel_breitwigner logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: rho !! positive resonance-to-width ratio
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, rho, loc, scale)
    end function rel_breitwigner_logsf

    pure elemental function rel_breitwigner_ppf(q, rho, loc, scale) result(y)
        !! Evaluate native rel_breitwigner ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: rho !! positive resonance-to-width ratio
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, rho, loc, scale)
    end function rel_breitwigner_ppf

    pure elemental function rel_breitwigner_isf(q, rho, loc, scale) result(y)
        !! Evaluate native rel_breitwigner isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: rho !! positive resonance-to-width ratio
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, rho, loc, scale)
    end function rel_breitwigner_isf
end module scifort_rel_breitwigner_probability_bridge
